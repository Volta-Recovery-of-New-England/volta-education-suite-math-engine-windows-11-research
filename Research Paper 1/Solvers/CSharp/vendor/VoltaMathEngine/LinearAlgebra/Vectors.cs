using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// An exact finite-dimensional vector over the rationals. A vector is not a list and not a 1 x n matrix; conversion to either is deliberate
/// (<see cref="ToColumnMatrix"/>, <see cref="ToRowMatrix"/>).
/// </summary>
public sealed class ExactVector : IEquatable<ExactVector>
{
    private readonly Rational[] _entries;

    public ExactVector(IEnumerable<Rational> entries)
    {
        _entries = entries.ToArray();
        if (_entries.Length == 0) throw new ArgumentException("A vector needs at least one entry.");
    }

    public static ExactVector Of(params long[] values) => new(values.Select(static v => new Rational(v, 1)));
    public static ExactVector Zero(int dimension) => new(Enumerable.Repeat(Rational.Zero, dimension));

    public int Dimension => _entries.Length;
    public Rational this[int index] => _entries[index];
    public IReadOnlyList<Rational> Entries => _entries;

    public static ExactVector operator +(ExactVector a, ExactVector b) { Same(a, b); return new(a._entries.Zip(b._entries, static (x, y) => x + y)); }
    public static ExactVector operator -(ExactVector a, ExactVector b) { Same(a, b); return new(a._entries.Zip(b._entries, static (x, y) => x - y)); }
    public static ExactVector operator *(Rational s, ExactVector v) => new(v._entries.Select(e => s * e));

    private static void Same(ExactVector a, ExactVector b)
    {
        if (a.Dimension != b.Dimension) throw new ArgumentException($"The vectors have different dimensions ({a.Dimension} and {b.Dimension}).");
    }

    /// <summary>The bilinear dot product. For rational entries it equals the inner product.</summary>
    public Rational Dot(ExactVector other)
    {
        Same(this, other);
        var sum = Rational.Zero;
        for (var i = 0; i < Dimension; i++) sum += _entries[i] * other._entries[i];
        return sum;
    }

    /// <summary>The 3D cross product. Other dimensions are rejected; a 7D product is not supported.</summary>
    public ExactVector Cross(ExactVector other)
    {
        if (Dimension != 3 || other.Dimension != 3) throw new ArgumentException("The cross product is defined here only for 3-dimensional vectors.");
        var (a, b) = (_entries, other._entries);
        return new([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]);
    }

    public Rational SquaredNorm() => Dot(this);
    public Rational Norm1() => _entries.Aggregate(Rational.Zero, static (s, e) => s + (e < Rational.Zero ? -e : e));
    public Rational NormInfinity() => _entries.Select(static e => e < Rational.Zero ? -e : e).Max();

    /// <summary>The Euclidean norm as an exact rational when the squared norm is a perfect square of a rational, otherwise null.</summary>
    public Rational? ExactEuclideanNorm()
    {
        var sq = SquaredNorm();
        var n = ISqrt(sq.Numerator);
        var d = ISqrt(sq.Denominator);
        return n * n == sq.Numerator && d * d == sq.Denominator ? new Rational(n, d) : null;
    }

    private static BigInteger ISqrt(BigInteger value)
    {
        if (value < 2) return value;
        // Newton from an over-estimate taken off the bit length, so entries far beyond the double range never pass through a double
        var x = BigInteger.One << (int)((value.GetBitLength() + 1) / 2);
        while (true)
        {
            var next = (x + value / x) >> 1;
            if (next >= x) return x;
            x = next;
        }
    }

    /// <summary>The Euclidean norm as a double. The squared norm stays exact, and the root is scaled by a power of two so entries beyond the double range still give the correct finite norm.</summary>
    public double EuclideanNorm()
    {
        var sq = SquaredNorm();
        if (sq.Numerator.IsZero) return 0;
        var shift = (int)Math.Max(0, 128 - (sq.Numerator.GetBitLength() - sq.Denominator.GetBitLength()));
        shift += shift & 1;
        var scaled = (sq.Numerator << shift) / sq.Denominator;
        return Math.ScaleB((double)ISqrt(scaled), -(shift / 2));
    }

    public ExactMatrix ToColumnMatrix() => new(Dimension, 1, _entries);
    public ExactMatrix ToRowMatrix() => new(1, Dimension, _entries);

    public bool Equals(ExactVector? other) => other is not null && _entries.AsSpan().SequenceEqual(other._entries);
    public override bool Equals(object? obj) => Equals(obj as ExactVector);
    public override int GetHashCode() => HashCode.Combine(Dimension, _entries[0].GetHashCode());
    public override string ToString() => "(" + string.Join(", ", _entries.Select(static e => e.ToString())) + ")";
}

/// <summary>A complex vector with both conventions kept apart: the bilinear <see cref="Dot"/> never conjugates, <see cref="InnerProduct"/> always conjugates the first argument.</summary>
public sealed class ComplexVector
{
    private readonly Complex[] _entries;

    public ComplexVector(IEnumerable<Complex> entries)
    {
        _entries = entries.ToArray();
        if (_entries.Length == 0) throw new ArgumentException("A vector needs at least one entry.");
    }

    public int Dimension => _entries.Length;
    public Complex this[int index] => _entries[index];

    public Complex Dot(ComplexVector other) { Same(other); return _entries.Zip(other._entries, static (x, y) => x * y).Aggregate(Complex.Zero, static (s, t) => s + t); }

    /// <summary>The conjugate-linear-in-the-first-argument inner product sum(conj(x_i) y_i). Convention metadata: <see cref="InnerProductConvention"/>.</summary>
    public Complex InnerProduct(ComplexVector other) { Same(other); return _entries.Zip(other._entries, static (x, y) => Complex.Conjugate(x) * y).Aggregate(Complex.Zero, static (s, t) => s + t); }

    public const string InnerProductConvention = "conjugate-linear in the first argument";

    public double Norm()
    {
        // scaled by the largest magnitude so squaring entries near the double limits neither overflows nor underflows
        var scale = _entries.Length == 0 ? 0 : _entries.Max(static e => Complex.Abs(e));
        if (scale == 0 || double.IsInfinity(scale)) return scale;
        return scale * Math.Sqrt(_entries.Sum(e => { var r = Complex.Abs(e) / scale; return r * r; }));
    }

    public static ComplexVector operator +(ComplexVector a, ComplexVector b) { a.Same(b); return new(a._entries.Zip(b._entries, static (x, y) => x + y)); }
    public static ComplexVector operator *(Complex s, ComplexVector v) => new(v._entries.Select(e => s * e));

    private void Same(ComplexVector other)
    {
        if (Dimension != other.Dimension) throw new ArgumentException("The vectors have different dimensions.");
    }
}

/// <summary>A linear combination kept as coefficients over named vector identities, so it can be evaluated later without copying entries into text.</summary>
public sealed record LinearCombination(ImmutableArray<(string VectorId, Rational Coefficient)> Terms)
{
    public ExactVector Evaluate(IReadOnlyDictionary<string, ExactVector> vectors)
    {
        ExactVector? total = null;
        foreach (var (id, coefficient) in Terms)
        {
            if (!vectors.TryGetValue(id, out var v)) throw new KeyNotFoundException($"No vector named {id}.");
            var scaled = coefficient * v;
            total = total is null ? scaled : total + scaled;
        }
        return total ?? throw new InvalidOperationException("A linear combination needs at least one term.");
    }
}

/// <summary>Vector-space operations over exact vectors: span membership, bases, orthogonality, projections and change of basis.</summary>
public static class VectorSpaces
{
    private static ExactMatrix Columns(IReadOnlyList<ExactVector> vectors)
    {
        if (vectors.Count == 0) throw new ArgumentException("At least one vector is needed.");
        if (vectors.Any(v => v.Dimension != vectors[0].Dimension)) throw new ArgumentException("The vectors must share a dimension.");
        return new(vectors[0].Dimension, vectors.Count, Enumerable.Range(0, vectors[0].Dimension).SelectMany(i => vectors.Select(v => v[i])));
    }

    /// <summary>Solves for coefficients expressing the target in the given vectors, or reports a non-membership witness (the contradiction row of the reduced system).</summary>
    public static LinearOutcome<ImmutableArray<Rational>> SpanCoefficients(IReadOnlyList<ExactVector> vectors, ExactVector target)
    {
        if (vectors.Count == 0 || target.Dimension != vectors[0].Dimension) return LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.DimensionMismatch, "span-membership", "The target and the spanning vectors must share a dimension.");
        var solution = Columns(vectors).Solve(target.Entries);
        return solution.Kind == SolutionKind.Inconsistent
            ? LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.Inconsistent, "span-membership", $"Not in the span: the reduced system contradicts itself at row {solution.ContradictionRow + 1}.")
            : LinearOutcome<ImmutableArray<Rational>>.Ok(solution.Particular, "linear-system", LinearExactness.Exact);
    }

    /// <summary>An independent subset of the given vectors, in their original order, with the same span.</summary>
    public static ImmutableArray<int> BasisIndices(IReadOnlyList<ExactVector> vectors) => Columns(vectors).RowEchelon().PivotColumns;

    public static bool AreIndependent(IReadOnlyList<ExactVector> vectors) => BasisIndices(vectors).Length == vectors.Count;

    public static bool AreOrthogonal(ExactVector a, ExactVector b) => a.Dot(b) == Rational.Zero;

    /// <summary>The projection of a vector onto a nonzero vector and the residual left over.</summary>
    public static LinearOutcome<(ExactVector Projection, ExactVector Residual, Rational Coefficient)> Project(ExactVector v, ExactVector onto)
    {
        var denominator = onto.Dot(onto);
        if (denominator == Rational.Zero) return LinearOutcome<(ExactVector, ExactVector, Rational)>.Fail(LinearStatus.InvalidArgument, "projection", "Cannot project onto the zero vector.");
        var coefficient = v.Dot(onto) / denominator;
        var projection = coefficient * onto;
        return LinearOutcome<(ExactVector, ExactVector, Rational)>.Ok((projection, v - projection, coefficient), "vector-projection", LinearExactness.Exact);
    }

    /// <summary>Classical Gram-Schmidt in exact arithmetic. Dependent vectors are reported by index and skipped; the result is orthogonal but not normalized (norms need roots).</summary>
    public static (ImmutableArray<ExactVector> Orthogonal, ImmutableArray<int> DependentIndices) GramSchmidt(IReadOnlyList<ExactVector> vectors)
    {
        var basis = new List<ExactVector>();
        var dependent = new List<int>();
        for (var k = 0; k < vectors.Count; k++)
        {
            var w = vectors[k];
            foreach (var b in basis) w -= (w.Dot(b) / b.Dot(b)) * b;
            if (w.Entries.All(static e => e == Rational.Zero)) dependent.Add(k); else basis.Add(w);
        }
        return ([.. basis], [.. dependent]);
    }

    /// <summary>Projection of a vector onto the span of an exact orthogonal basis.</summary>
    public static (ExactVector Projection, ExactVector Residual) ProjectOntoSubspace(ExactVector v, IReadOnlyList<ExactVector> spanning)
    {
        var (orthogonal, _) = GramSchmidt(spanning);
        var projection = ExactVector.Zero(v.Dimension);
        foreach (var b in orthogonal) projection += (v.Dot(b) / b.Dot(b)) * b;
        return (projection, v - projection);
    }

    /// <summary>Coordinates of a vector relative to an ordered basis. Dependent or incompatible bases are rejected.</summary>
    public static LinearOutcome<ExactVector> CoordinatesIn(IReadOnlyList<ExactVector> basis, ExactVector vector)
    {
        if (basis.Count == 0 || basis.Count != basis[0].Dimension) return LinearOutcome<ExactVector>.Fail(LinearStatus.DimensionMismatch, "coordinates", "An ordered basis of the ambient space needs exactly as many vectors as the dimension.");
        if (!AreIndependent(basis)) return LinearOutcome<ExactVector>.Fail(LinearStatus.Singular, "coordinates", "The vectors are dependent, so they are not a basis.");
        var coefficients = SpanCoefficients(basis, vector);
        return coefficients.IsOk ? LinearOutcome<ExactVector>.Ok(new(coefficients.Value!), "basis-solve", LinearExactness.Exact) : LinearOutcome<ExactVector>.Fail(coefficients.Status, "coordinates", coefficients.Diagnostic ?? "");
    }

    /// <summary>The matrix that converts coordinates relative to <paramref name="from"/> into coordinates relative to <paramref name="to"/>.</summary>
    public static LinearOutcome<ExactMatrix> ChangeOfBasis(IReadOnlyList<ExactVector> from, IReadOnlyList<ExactVector> to)
    {
        if (from.Count != to.Count || from.Count == 0 || from.Count != from[0].Dimension || to.Any(v => v.Dimension != from[0].Dimension))
            return LinearOutcome<ExactMatrix>.Fail(LinearStatus.DimensionMismatch, "change-of-basis", "Both bases must span the same ambient space.");
        if (!AreIndependent(from) || !AreIndependent(to)) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.Singular, "change-of-basis", "A set of dependent vectors is not a basis.");
        var inverse = Columns(to).Inverse();
        return LinearOutcome<ExactMatrix>.Ok(inverse.Value! * Columns(from), "basis-inverse-product", LinearExactness.Exact);
    }

    /// <summary>A basis of the sum of two subspaces.</summary>
    public static ImmutableArray<ExactVector> SumBasis(IReadOnlyList<ExactVector> u, IReadOnlyList<ExactVector> v)
    {
        var all = u.Concat(v).ToArray();
        return [.. BasisIndices(all).Select(i => all[i])];
    }

    /// <summary>A basis of the intersection of two subspaces by solving [U | -V] c = 0 and mapping the U-part back.</summary>
    public static ImmutableArray<ExactVector> IntersectionBasis(IReadOnlyList<ExactVector> u, IReadOnlyList<ExactVector> v)
    {
        var block = Columns([.. u, .. v.Select(static x => -Rational.One * x)]);
        var result = new List<ExactVector>();
        foreach (var solution in block.NullSpaceBasis())
        {
            ExactVector w = ExactVector.Zero(u[0].Dimension);
            for (var i = 0; i < u.Count; i++) w += solution[i] * u[i];
            result.Add(w);
        }
        var independent = result.Count == 0 ? [] : BasisIndices(result).Select(i => result[i]).ToImmutableArray();
        return independent;
    }
}
