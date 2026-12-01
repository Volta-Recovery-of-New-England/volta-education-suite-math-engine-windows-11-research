using System.Collections.Immutable;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// An n-dimensional array of real numbers with an explicit shape, stored row-major (the last index varies fastest). Rank 0 is a scalar, rank 1 a vector,
/// rank 2 a matrix-shaped array. Supported operations: indexing and slicing, elementwise arithmetic with an opt-in broadcasting rule, outer product,
/// contraction over declared axis pairs, a structured einsum, reshape and axis permutation. Bound: <see cref="LinearResourceProfile.MaximumTensorElements"/>.
/// This is not a general tensor algebra system: there is no symbolic index notation, symmetry storage or covariant/contravariant bookkeeping.
/// </summary>
public sealed class Tensor : IEquatable<Tensor>
{
    private readonly double[] _data;

    public Tensor(IReadOnlyList<int> shape, IEnumerable<double> data)
    {
        if (shape.Any(static d => d < 0)) throw new ArgumentException("A dimension cannot be negative.");
        Shape = [.. shape];
        var count = Count(Shape);
        if (count > LinearResourceProfile.Standard.MaximumTensorElements) throw new ArgumentException("The tensor has more elements than the supported bound.");
        _data = data.ToArray();
        if (_data.Length != count) throw new ArgumentException($"The shape needs {count} entries but {_data.Length} were given.");
    }

    public ImmutableArray<int> Shape { get; }
    public int Rank => Shape.Length;
    public int Length => _data.Length;
    public double this[params int[] index] => _data[Offset(index)];
    public IReadOnlyList<double> Data => _data;

    public static Tensor Scalar(double value) => new([], [value]);
    public static Tensor FromVector(IReadOnlyList<double> values) => new([values.Count], values);
    public static Tensor FromMatrix(DenseMatrix m) => new([m.Rows, m.Columns], m.ToArrays().SelectMany(static r => r));
    public static Tensor Zeros(IReadOnlyList<int> shape) => new(shape, new double[Count([.. shape])]);

    public DenseMatrix ToMatrix()
    {
        if (Rank != 2) throw new InvalidOperationException("Only a rank-2 tensor converts to a matrix.");
        return new(Shape[0], Shape[1], _data);
    }

    private static int Count(ImmutableArray<int> shape)
    {
        long count = 1;
        foreach (var d in shape) { count *= d; if (count > int.MaxValue) throw new ArgumentException("The tensor is too large."); }
        return (int)count;
    }

    private int Offset(int[] index)
    {
        if (index.Length != Rank) throw new IndexOutOfRangeException($"A rank-{Rank} tensor needs {Rank} indices, not {index.Length}.");
        var offset = 0;
        for (var axis = 0; axis < Rank; axis++)
        {
            var i = index[axis] < 0 ? index[axis] + Shape[axis] : index[axis];
            if (i < 0 || i >= Shape[axis]) throw new IndexOutOfRangeException($"Index {index[axis]} is outside axis {axis} of length {Shape[axis]}.");
            offset = offset * Shape[axis] + i;
        }
        return offset;
    }

    private static int[] Unravel(int offset, ImmutableArray<int> shape)
    {
        var index = new int[shape.Length];
        for (var axis = shape.Length - 1; axis >= 0; axis--)
        {
            index[axis] = offset % shape[axis];
            offset /= shape[axis];
        }
        return index;
    }

    public bool Equals(Tensor? other) => other is not null && Shape.SequenceEqual(other.Shape) && _data.AsSpan().SequenceEqual(other._data);
    public override bool Equals(object? obj) => Equals(obj as Tensor);
    public override int GetHashCode() => HashCode.Combine(Rank, Length);

    // ---- indexing and slicing ----------------------------------------------------------------------------------------------------------------------

    /// <summary>Fixes one axis at an index, removing that axis (a subrank result). Negative indices count from the end.</summary>
    public Tensor Select(int axis, int index)
    {
        CheckAxis(axis);
        var i = index < 0 ? index + Shape[axis] : index;
        if (i < 0 || i >= Shape[axis]) throw new IndexOutOfRangeException($"Index {index} is outside axis {axis} of length {Shape[axis]}.");
        var shape = Shape.RemoveAt(axis);
        var result = new double[Count(shape)];
        for (var k = 0; k < result.Length; k++)
        {
            var target = Unravel(k, shape);
            var source = target.ToList();
            source.Insert(axis, i);
            result[k] = this[[.. source]];
        }
        return new(shape, result);
    }

    /// <summary>A shape-preserving slice [start, stop) along one axis. An empty slice is allowed and gives a zero-length axis.</summary>
    public Tensor Slice(int axis, int start, int stop)
    {
        CheckAxis(axis);
        if (start < 0 || stop > Shape[axis] || start > stop) throw new IndexOutOfRangeException($"The slice [{start}, {stop}) is outside axis {axis} of length {Shape[axis]}.");
        var shape = Shape.SetItem(axis, stop - start);
        var result = new double[Count(shape)];
        for (var k = 0; k < result.Length; k++)
        {
            var target = Unravel(k, shape);
            target[axis] += start;
            result[k] = this[target];
        }
        return new(shape, result);
    }

    private void CheckAxis(int axis)
    {
        if (axis < 0 || axis >= Rank) throw new ArgumentOutOfRangeException(nameof(axis), $"Axis {axis} does not exist on a rank-{Rank} tensor.");
    }

    // ---- elementwise -------------------------------------------------------------------------------------------------------------------------------

    public static Tensor operator +(Tensor a, Tensor b) => Elementwise(a, b, static (x, y) => x + y);
    public static Tensor operator -(Tensor a, Tensor b) => Elementwise(a, b, static (x, y) => x - y);
    public static Tensor operator *(double s, Tensor a) => new(a.Shape, a._data.Select(v => s * v));

    /// <summary>Elementwise combination of two tensors of the same shape. Mismatched shapes are rejected; use <see cref="Broadcast"/> to opt in to expansion.</summary>
    public static Tensor Elementwise(Tensor a, Tensor b, Func<double, double, double> op)
    {
        if (!a.Shape.SequenceEqual(b.Shape)) throw new ArgumentException($"The shapes ({string.Join("x", a.Shape)}) and ({string.Join("x", b.Shape)}) differ; no silent broadcasting is applied.");
        return new(a.Shape, a._data.Zip(b._data, op));
    }

    /// <summary>The shape two tensors broadcast to under the trailing-axes rule (each pair of axes must be equal or one of them 1), or null if they do not.</summary>
    public static ImmutableArray<int>? BroadcastShape(ImmutableArray<int> a, ImmutableArray<int> b)
    {
        var rank = Math.Max(a.Length, b.Length);
        var result = new int[rank];
        for (var k = 1; k <= rank; k++)
        {
            var x = k <= a.Length ? a[^k] : 1;
            var y = k <= b.Length ? b[^k] : 1;
            if (x != y && x != 1 && y != 1) return null;
            result[^k] = x == 1 ? y : x;
        }
        return [.. result];
    }

    /// <summary>Combines two tensors after expanding them to their broadcast shape. The resulting shape is computed before any entry is touched.</summary>
    public static Tensor Broadcast(Tensor a, Tensor b, Func<double, double, double> op)
    {
        var shape = BroadcastShape(a.Shape, b.Shape) ?? throw new ArgumentException($"The shapes ({string.Join("x", a.Shape)}) and ({string.Join("x", b.Shape)}) cannot be broadcast together.");
        var result = new double[Count(shape)];
        for (var k = 0; k < result.Length; k++)
        {
            var index = Unravel(k, shape);
            result[k] = op(a[Align(index, a.Shape)], b[Align(index, b.Shape)]);
        }
        return new(shape, result);
    }

    private static int[] Align(int[] index, ImmutableArray<int> shape)
    {
        var aligned = new int[shape.Length];
        for (var k = 1; k <= shape.Length; k++) aligned[^k] = shape[^k] == 1 ? 0 : index[^k];
        return aligned;
    }

    // ---- products and contraction -------------------------------------------------------------------------------------------------------------

    /// <summary>The tensor (outer) product: shapes are concatenated and entries are the products.</summary>
    public static Tensor Outer(Tensor a, Tensor b)
    {
        var shape = a.Shape.AddRange(b.Shape);
        var result = new double[Count(shape)];
        var bLength = b.Length;
        for (var i = 0; i < a.Length; i++) for (var j = 0; j < bLength; j++) result[i * bLength + j] = a._data[i] * b._data[j];
        return new(shape, result);
    }

    /// <summary>Contracts the declared pairs of axes (the first axis of each pair on this tensor, the second on the other), summing over them.</summary>
    public static Tensor Contract(Tensor a, Tensor b, IReadOnlyList<(int AxisA, int AxisB)> pairs)
    {
        foreach (var (x, y) in pairs)
        {
            a.CheckAxis(x);
            b.CheckAxis(y);
            if (a.Shape[x] != b.Shape[y]) throw new ArgumentException($"Axis {x} has length {a.Shape[x]} but axis {y} of the other tensor has length {b.Shape[y]}.");
        }
        if (pairs.Select(static p => p.AxisA).Distinct().Count() != pairs.Count || pairs.Select(static p => p.AxisB).Distinct().Count() != pairs.Count)
            throw new ArgumentException("An axis can be contracted only once.");
        var freeA = Enumerable.Range(0, a.Rank).Where(k => pairs.All(p => p.AxisA != k)).ToArray();
        var freeB = Enumerable.Range(0, b.Rank).Where(k => pairs.All(p => p.AxisB != k)).ToArray();
        var shape = ImmutableArray.CreateRange(freeA.Select(k => a.Shape[k]).Concat(freeB.Select(k => b.Shape[k])));
        var sumShape = ImmutableArray.CreateRange(pairs.Select(p => a.Shape[p.AxisA]));
        var sumCount = Count(sumShape);
        var result = new double[Count(shape)];
        for (var k = 0; k < result.Length; k++)
        {
            var free = Unravel(k, shape);
            var ia = new int[a.Rank];
            var ib = new int[b.Rank];
            for (var f = 0; f < freeA.Length; f++) ia[freeA[f]] = free[f];
            for (var f = 0; f < freeB.Length; f++) ib[freeB[f]] = free[freeA.Length + f];
            double sum = 0;
            for (var s = 0; s < sumCount; s++)
            {
                var summed = Unravel(s, sumShape);
                for (var p = 0; p < pairs.Count; p++) { ia[pairs[p].AxisA] = summed[p]; ib[pairs[p].AxisB] = summed[p]; }
                sum += a[ia] * b[ib];
            }
            result[k] = sum;
        }
        return new(shape, result);
    }

    /// <summary>The trace over two axes of the same tensor (a contraction of a tensor with itself): sums entries where the two indices agree.</summary>
    public Tensor Trace(int axis1, int axis2)
    {
        CheckAxis(axis1);
        CheckAxis(axis2);
        if (axis1 == axis2 || Shape[axis1] != Shape[axis2]) throw new ArgumentException("The traced axes must be two different axes of equal length.");
        var keep = Enumerable.Range(0, Rank).Where(k => k != axis1 && k != axis2).ToArray();
        var shape = ImmutableArray.CreateRange(keep.Select(k => Shape[k]));
        var result = new double[Count(shape)];
        for (var k = 0; k < result.Length; k++)
        {
            var free = Unravel(k, shape);
            var index = new int[Rank];
            for (var f = 0; f < keep.Length; f++) index[keep[f]] = free[f];
            double sum = 0;
            for (var d = 0; d < Shape[axis1]; d++) { index[axis1] = d; index[axis2] = d; sum += this[index]; }
            result[k] = sum;
        }
        return new(shape, result);
    }

    /// <summary>
    /// A structured Einstein summation: a comma-separated list of input subscripts, an arrow and an output subscript, such as <c>ij,jk-&gt;ik</c>. Labels are
    /// single letters; a label repeated across or within inputs and absent from the output is summed. Nothing is parsed as code.
    /// </summary>
    public static Tensor Einsum(string expression, params Tensor[] operands)
    {
        var arrow = expression.IndexOf("->", StringComparison.Ordinal);
        if (arrow < 0) throw new ArgumentException("The einsum expression needs '->' and an output subscript.");
        var inputs = expression[..arrow].Split(',').Select(static s => s.Trim()).ToArray();
        var output = expression[(arrow + 2)..].Trim();
        if (inputs.Length != operands.Length) throw new ArgumentException("The number of subscripts does not match the number of operands.");
        if (!(expression.Replace(",", "").Replace("->", "")).All(static c => char.IsAsciiLetter(c))) throw new ArgumentException("Only single ASCII letters are allowed as index labels.");
        var sizes = new Dictionary<char, int>();
        for (var t = 0; t < operands.Length; t++)
        {
            if (inputs[t].Length != operands[t].Rank) throw new ArgumentException($"Operand {t} has rank {operands[t].Rank} but subscript '{inputs[t]}'.");
            for (var k = 0; k < inputs[t].Length; k++)
            {
                var label = inputs[t][k];
                if (sizes.TryGetValue(label, out var size) && size != operands[t].Shape[k]) throw new ArgumentException($"Label '{label}' is used with lengths {size} and {operands[t].Shape[k]}.");
                sizes[label] = operands[t].Shape[k];
            }
        }
        if (output.Distinct().Count() != output.Length || output.Any(c => !sizes.ContainsKey(c))) throw new ArgumentException("The output subscript must list distinct labels that appear in the inputs.");
        var summed = sizes.Keys.Where(c => !output.Contains(c)).ToArray();
        var outShape = ImmutableArray.CreateRange(output.Select(c => sizes[c]));
        var sumShape = ImmutableArray.CreateRange(summed.Select(c => sizes[c]));
        var sumCount = Count(sumShape);
        var result = new double[Count(outShape)];
        for (var k = 0; k < result.Length; k++)
        {
            var outIndex = Unravel(k, outShape);
            var values = new Dictionary<char, int>();
            for (var o = 0; o < output.Length; o++) values[output[o]] = outIndex[o];
            double total = 0;
            for (var s = 0; s < sumCount; s++)
            {
                var sIndex = Unravel(s, sumShape);
                for (var q = 0; q < summed.Length; q++) values[summed[q]] = sIndex[q];
                var product = 1.0;
                for (var t = 0; t < operands.Length; t++) product *= operands[t][[.. inputs[t].Select(c => values[c])]];
                total += product;
            }
            result[k] = total;
        }
        return new(outShape, result);
    }

    // ---- reshape and permutation -------------------------------------------------------------------------------------------------------------

    /// <summary>Reshapes in row-major order. At most one dimension may be given as -1 and is inferred from the element count.</summary>
    public Tensor Reshape(params int[] shape)
    {
        var inferred = shape.Count(static d => d == -1);
        if (inferred > 1) throw new ArgumentException("Only one dimension can be inferred.");
        var resolved = shape.ToArray();
        if (inferred == 1)
        {
            var known = shape.Where(static d => d != -1).Aggregate(1L, static (p, d) => p * d);
            if (known == 0 || Length % known != 0) throw new ArgumentException("The inferred dimension does not divide the element count.");
            resolved[Array.IndexOf(shape, -1)] = (int)(Length / known);
        }
        if (resolved.Any(static d => d < 0) || resolved.Aggregate(1L, static (p, d) => p * d) != Length) throw new ArgumentException("The new shape must keep the element count.");
        return new(resolved, _data);
    }

    public Tensor Flatten() => Reshape(Length);

    /// <summary>Reorders the axes: axis k of the result is axis <paramref name="permutation"/>[k] of this tensor. A matrix transpose is the permutation (1, 0).</summary>
    public Tensor Permute(params int[] permutation)
    {
        if (permutation.Length != Rank || permutation.Distinct().Count() != Rank || permutation.Any(p => p < 0 || p >= Rank)) throw new ArgumentException("The permutation must list each axis exactly once.");
        var shape = ImmutableArray.CreateRange(permutation.Select(p => Shape[p]));
        var result = new double[Length];
        for (var k = 0; k < result.Length; k++)
        {
            var target = Unravel(k, shape);
            var source = new int[Rank];
            for (var axis = 0; axis < Rank; axis++) source[permutation[axis]] = target[axis];
            result[k] = this[source];
        }
        return new(shape, result);
    }

    public override string ToString() => $"Tensor[{string.Join("x", Shape)}]";
}
