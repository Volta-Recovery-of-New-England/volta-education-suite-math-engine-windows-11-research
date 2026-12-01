using System.Collections.Immutable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>An exponent vector for a fixed number of variables, compared by value.</summary>
internal sealed class MultiIndex : IEquatable<MultiIndex>
{
    private readonly int[] _exponents;
    private readonly int _hash;

    internal MultiIndex(IReadOnlyList<int> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        _exponents = [.. exponents];
        if (_exponents.Any(static e => e < 0)) throw new ArgumentException("Exponents must be nonnegative.", nameof(exponents));
        TotalDegree = _exponents.Sum();
        var hash = new HashCode();
        foreach (var e in _exponents) hash.Add(e);
        _hash = hash.ToHashCode();
    }

    internal static MultiIndex Zero(int variables) => new(new int[variables]);

    internal static MultiIndex Unit(int variables, int index)
    {
        var exponents = new int[variables];
        exponents[index] = 1;
        return new(exponents);
    }

    internal int Count => _exponents.Length;
    internal int TotalDegree { get; }
    internal int this[int index] => _exponents[index];
    internal IReadOnlyList<int> Exponents => _exponents;

    internal MultiIndex Add(MultiIndex other)
    {
        var sum = new int[_exponents.Length];
        for (var i = 0; i < sum.Length; i++) sum[i] = _exponents[i] + other._exponents[i];
        return new(sum);
    }

    internal MultiIndex WithExponent(int index, int exponent)
    {
        var copy = (int[])_exponents.Clone();
        copy[index] = exponent;
        return new(copy);
    }

    /// <summary>Every exponent vector in <paramref name="variables"/> variables of total degree exactly <paramref name="degree"/>, in a fixed order.</summary>
    internal static IReadOnlyList<MultiIndex> OfDegree(int variables, int degree)
    {
        var result = new List<MultiIndex>();
        var current = new int[variables];
        void Fill(int position, int remaining)
        {
            if (position == variables - 1) { current[position] = remaining; result.Add(new(current)); return; }
            for (var e = remaining; e >= 0; e--) { current[position] = e; Fill(position + 1, remaining - e); }
        }
        if (variables == 0) { if (degree == 0) result.Add(new([])); return result; }
        Fill(0, degree);
        return result;
    }

    public bool Equals(MultiIndex? other) => other is not null && _exponents.AsSpan().SequenceEqual(other._exponents);
    public override bool Equals(object? obj) => Equals(obj as MultiIndex);
    public override int GetHashCode() => _hash;
    public override string ToString() => "(" + string.Join(",", _exponents) + ")";
}

/// <summary>
/// An exact truncated power series in a fixed number of variables with rational coefficients. <see cref="Order"/> is the total degree through which
/// every coefficient is known exactly; terms of higher degree are not stored and are not known. Every operation states the order its result is exact
/// to: sums and products keep the smaller order, a derivative loses one, and composition with series that vanish at the origin keeps the smaller order.
/// </summary>
internal sealed class TruncatedMultivariateSeries
{
    private TruncatedMultivariateSeries(int variables, int order, ImmutableDictionary<MultiIndex, Rational> terms)
    {
        Variables = variables;
        Order = order;
        Terms = terms;
    }

    internal int Variables { get; }
    internal int Order { get; }
    internal ImmutableDictionary<MultiIndex, Rational> Terms { get; }
    internal bool IsZero => Terms.IsEmpty;

    private static TruncatedMultivariateSeries Build(int variables, int order, IEnumerable<KeyValuePair<MultiIndex, Rational>> terms)
    {
        if (variables < 0) throw new ArgumentOutOfRangeException(nameof(variables));
        if (order < 0) throw new ArgumentOutOfRangeException(nameof(order), "A truncated series must be known at least through degree 0.");
        var builder = ImmutableDictionary.CreateBuilder<MultiIndex, Rational>();
        foreach (var (index, coefficient) in terms)
        {
            if (index.Count != variables) throw new ArgumentException("An exponent vector has the wrong number of variables.");
            if (index.TotalDegree > order || coefficient == Rational.Zero) continue;
            builder[index] = builder.TryGetValue(index, out var existing) ? existing + coefficient : coefficient;
            if (builder[index] == Rational.Zero) builder.Remove(index);
        }
        return new(variables, order, builder.ToImmutable());
    }

    internal static TruncatedMultivariateSeries Zero(int variables, int order) => Build(variables, order, []);

    internal static TruncatedMultivariateSeries Constant(int variables, int order, Rational value) =>
        Build(variables, order, [new(MultiIndex.Zero(variables), value)]);

    internal static TruncatedMultivariateSeries Variable(int variables, int order, int index)
    {
        if (index < 0 || index >= variables) throw new ArgumentOutOfRangeException(nameof(index));
        return Build(variables, order, [new(MultiIndex.Unit(variables, index), Rational.One)]);
    }

    internal static TruncatedMultivariateSeries FromTerms(int variables, int order, IEnumerable<KeyValuePair<MultiIndex, Rational>> terms) =>
        Build(variables, order, terms);

    /// <summary>A polynomial in the named variables, truncated at <paramref name="order"/>. Every symbol of the polynomial must be one of the names.</summary>
    internal static TruncatedMultivariateSeries FromPolynomial(SparsePolynomial polynomial, IReadOnlyList<string> names, int order)
    {
        ArgumentNullException.ThrowIfNull(polynomial);
        ArgumentNullException.ThrowIfNull(names);
        var terms = new List<KeyValuePair<MultiIndex, Rational>>();
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var exponents = new int[names.Count];
            foreach (var (name, exponent) in monomial.Exponents)
            {
                var position = IndexOf(names, name);
                if (position < 0) throw new ArgumentException($"The polynomial uses {name}, which is not one of the series variables.", nameof(polynomial));
                exponents[position] = exponent;
            }
            terms.Add(new(new MultiIndex(exponents), coefficient));
        }
        return Build(names.Count, order, terms);
    }

    /// <summary>The stored terms as a polynomial in the named variables.</summary>
    internal SparsePolynomial ToPolynomial(IReadOnlyList<string> names)
    {
        ArgumentNullException.ThrowIfNull(names);
        if (names.Count != Variables) throw new ArgumentException("One name per series variable is needed.", nameof(names));
        var result = SparsePolynomial.Zero;
        foreach (var (index, coefficient) in Terms)
        {
            var exponents = new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase);
            for (var i = 0; i < Variables; i++) if (index[i] > 0) exponents[names[i]] = index[i];
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), coefficient));
        }
        return result;
    }

    internal Rational Coefficient(params int[] exponents)
    {
        var index = new MultiIndex(exponents);
        if (index.Count != Variables) throw new ArgumentException("The exponent vector has the wrong number of variables.", nameof(exponents));
        if (index.TotalDegree > Order) throw new ArgumentOutOfRangeException(nameof(exponents), $"Degree {index.TotalDegree} is beyond the known order {Order}.");
        return Terms.GetValueOrDefault(index, Rational.Zero);
    }

    /// <summary>The terms of total degree exactly <paramref name="degree"/>, as a series of the same order.</summary>
    internal TruncatedMultivariateSeries HomogeneousPart(int degree)
    {
        if (degree > Order) throw new ArgumentOutOfRangeException(nameof(degree), $"Degree {degree} is beyond the known order {Order}.");
        return Build(Variables, Order, Terms.Where(t => t.Key.TotalDegree == degree));
    }

    /// <summary>The lowest total degree with a nonzero coefficient, or null when every known coefficient is zero.</summary>
    internal int? Valuation => Terms.IsEmpty ? null : Terms.Keys.Min(static k => k.TotalDegree);

    internal TruncatedMultivariateSeries Truncate(int order)
    {
        if (order > Order) throw new ArgumentOutOfRangeException(nameof(order), $"The series is only known through degree {Order}.");
        return Build(Variables, order, Terms);
    }

    private void RequireCompatible(TruncatedMultivariateSeries other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (other.Variables != Variables) throw new ArgumentException("The series have different numbers of variables.");
    }

    internal TruncatedMultivariateSeries Add(TruncatedMultivariateSeries other)
    {
        RequireCompatible(other);
        return Build(Variables, Math.Min(Order, other.Order), Terms.Concat(other.Terms));
    }

    internal TruncatedMultivariateSeries Negate() => Build(Variables, Order, Terms.Select(static t => new KeyValuePair<MultiIndex, Rational>(t.Key, -t.Value)));

    internal TruncatedMultivariateSeries Subtract(TruncatedMultivariateSeries other) => Add(other.Negate());

    internal TruncatedMultivariateSeries Scale(Rational factor) =>
        Build(Variables, Order, Terms.Select(t => new KeyValuePair<MultiIndex, Rational>(t.Key, factor * t.Value)));

    internal TruncatedMultivariateSeries Multiply(TruncatedMultivariateSeries other)
    {
        RequireCompatible(other);
        var order = Math.Min(Order, other.Order);
        var sum = new Dictionary<MultiIndex, Rational>();
        foreach (var (left, a) in Terms)
            foreach (var (right, b) in other.Terms)
            {
                if (left.TotalDegree + right.TotalDegree > order) continue;
                var index = left.Add(right);
                sum[index] = sum.TryGetValue(index, out var existing) ? existing + a * b : a * b;
            }
        return Build(Variables, order, sum);
    }

    internal TruncatedMultivariateSeries Power(int exponent)
    {
        if (exponent < 0) throw new ArgumentOutOfRangeException(nameof(exponent));
        var result = Constant(Variables, Order, Rational.One);
        var factor = this;
        while (exponent > 0)
        {
            if ((exponent & 1) == 1) result = result.Multiply(factor);
            exponent >>= 1;
            if (exponent > 0) factor = factor.Multiply(factor);
        }
        return result;
    }

    /// <summary>∂/∂x_index, known through one degree less.</summary>
    internal TruncatedMultivariateSeries PartialDerivative(int index)
    {
        if (index < 0 || index >= Variables) throw new ArgumentOutOfRangeException(nameof(index));
        if (Order == 0) throw new InvalidOperationException("A series known only through degree 0 has no known derivative.");
        return Build(Variables, Order - 1, Terms.Where(t => t.Key[index] > 0)
            .Select(t => new KeyValuePair<MultiIndex, Rational>(t.Key.WithExponent(index, t.Key[index] - 1), new Rational(t.Key[index], 1) * t.Value)));
    }

    /// <summary>
    /// A polynomial in the named variables evaluated at the given series: each name is replaced by its series. The result is exact through the smallest
    /// order among the arguments, whatever their constant terms.
    /// </summary>
    internal static TruncatedMultivariateSeries Substitute(SparsePolynomial polynomial, IReadOnlyList<string> names, IReadOnlyList<TruncatedMultivariateSeries> values)
    {
        ArgumentNullException.ThrowIfNull(polynomial);
        ArgumentNullException.ThrowIfNull(names);
        ArgumentNullException.ThrowIfNull(values);
        if (names.Count != values.Count || values.Count == 0) throw new ArgumentException("One series per name is needed.");
        var variables = values[0].Variables;
        if (values.Any(v => v.Variables != variables)) throw new ArgumentException("The series have different numbers of variables.");
        var order = values.Min(static v => v.Order);
        var powers = new Dictionary<(int, int), TruncatedMultivariateSeries>();
        TruncatedMultivariateSeries PowerOf(int position, int exponent)
        {
            if (powers.TryGetValue((position, exponent), out var cached)) return cached;
            var value = exponent == 1 ? values[position].Truncate(order) : PowerOf(position, exponent - 1).Multiply(values[position].Truncate(order));
            powers[(position, exponent)] = value;
            return value;
        }
        var result = Zero(variables, order);
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var term = Constant(variables, order, coefficient);
            foreach (var (name, exponent) in monomial.Exponents)
            {
                var position = IndexOf(names, name);
                if (position < 0) throw new ArgumentException($"The polynomial uses {name}, which has no series to substitute.", nameof(polynomial));
                term = term.Multiply(PowerOf(position, exponent));
            }
            result = result.Add(term);
        }
        return result;
    }

    /// <summary>
    /// This series with its variables replaced by <paramref name="inner"/>, which must vanish at the origin so that the unknown terms beyond this series'
    /// order only reach degrees beyond it. Exact through the smaller of the two orders.
    /// </summary>
    internal TruncatedMultivariateSeries Compose(IReadOnlyList<TruncatedMultivariateSeries> inner)
    {
        ArgumentNullException.ThrowIfNull(inner);
        if (inner.Count != Variables || inner.Count == 0) throw new ArgumentException("One inner series per variable is needed.", nameof(inner));
        var variables = inner[0].Variables;
        if (inner.Any(s => s.Variables != variables)) throw new ArgumentException("The inner series have different numbers of variables.", nameof(inner));
        if (inner.Any(s => s.Terms.ContainsKey(MultiIndex.Zero(variables))))
            throw new ArgumentException("Composition needs inner series without constant terms.", nameof(inner));
        var order = Math.Min(Order, inner.Min(static s => s.Order));
        var names = Enumerable.Range(0, Variables).Select(static i => $"t{i}").ToArray();
        return Substitute(Truncate(order).ToPolynomial(names), names, [.. inner.Select(s => s.Truncate(order))]);
    }

    /// <summary>Same order and the same coefficients.</summary>
    internal bool SameAs(TruncatedMultivariateSeries other) =>
        other.Variables == Variables && other.Order == Order && other.Terms.Count == Terms.Count &&
        Terms.All(t => other.Terms.TryGetValue(t.Key, out var value) && value == t.Value);

    private static int IndexOf(IReadOnlyList<string> names, string name)
    {
        for (var i = 0; i < names.Count; i++) if (names[i].Equals(name, StringComparison.OrdinalIgnoreCase)) return i;
        return -1;
    }

    public override string ToString() =>
        (Terms.IsEmpty ? "0" : string.Join(" + ", Terms.OrderBy(static t => t.Key.TotalDegree).Select(static t => $"{t.Value}*x^{t.Key}"))) + $" + O({Order + 1})";
}
