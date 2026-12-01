using System.Collections.Immutable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.Groebner;

/// <summary>
/// A monomial order on exponent vectors of length n, with the first variable largest. An order object is built only after its axioms were checked
/// (total, multiplicative, well-ordered), so every division that uses it terminates. Compare returns a positive number when a is larger than b.
/// </summary>
public abstract class MonomialOrder : IComparer<Monomial>
{
    protected MonomialOrder(int variables) => Variables = variables;

    public int Variables { get; }

    /// <summary>A short name such as lex, grevlex, weighted(1, 2; lex) or block(1 | 2).</summary>
    public abstract string Name { get; }

    /// <summary>The rule in words, recorded with every answer.</summary>
    public abstract string Rule { get; }

    public abstract int Compare(Monomial? a, Monomial? b);

    /// <summary>The same rule restricted to the variables from..to−1; only lex, grlex and grevlex have it, which is what a block order uses.</summary>
    internal virtual bool HasRange => false;
    internal virtual int CompareRange(Monomial a, Monomial b, int from, int to) => throw new InvalidOperationException("this order has no block form");

    /// <summary>Whether two orders compare every pair of monomials the same way, so reduced bases for them can be compared.</summary>
    public bool SameAs(MonomialOrder other) => Variables == other.Variables && Name == other.Name;

    public static MonomialOrder Lex(int variables) => new LexOrder(variables);
    public static MonomialOrder Grlex(int variables) => new GradedOrder(variables, reverse: false);
    public static MonomialOrder Grevlex(int variables) => new GradedOrder(variables, reverse: true);

    /// <summary>
    /// A weight order: compare w·α, then break ties by the tiebreak order. A negative weight is a local order (power series rings) and is refused; a
    /// zero weight is accepted because the tiebreak, itself a monomial order, keeps 1 the smallest monomial.
    /// </summary>
    public static MonomialOrder Weighted(IReadOnlyList<Rational> weights, MonomialOrder tiebreak)
    {
        if (weights.Count != tiebreak.Variables)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the weight vector has {weights.Count} entries for {tiebreak.Variables} variables");
        if (weights.Any(static w => w < Rational.Zero))
            throw new GroebnerRefusal(GroebnerCodes.LocalOrder, "a negative weight gives a local order, which orders power series rather than polynomials; every weight must be ≥ 0");
        return new WeightedOrder([.. weights], tiebreak);
    }

    /// <summary>A block (elimination) order: the first k variables are compared first by the first order, ties by the second order on the rest.</summary>
    public static MonomialOrder Block(int variables, int k, MonomialOrder first, MonomialOrder second)
    {
        if (k < 1 || k >= variables)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"a block order needs 1 ≤ k < {variables} variables in its first block");
        if (!first.HasRange || !second.HasRange)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "each block of a block order is ordered by lex, grlex or grevlex");
        return new BlockOrder(variables, k, first, second);
    }

    /// <summary>
    /// A matrix order: compare the vectors Mα lexicographically. It is a well-order exactly when the first nonzero entry of every column is positive,
    /// and a total order exactly when M has rank n (otherwise distinct monomials can tie).
    /// </summary>
    public static MonomialOrder Matrix(Rational[,] rows)
    {
        var m = rows.GetLength(0);
        var n = rows.GetLength(1);
        for (var j = 0; j < n; j++)
        {
            var nonzero = Enumerable.Range(0, m).Select(i => rows[i, j]).Where(static v => v != Rational.Zero).ToList();
            if (nonzero.Count == 0)
                throw new GroebnerRefusal(GroebnerCodes.NonWellOrder, $"column {j + 1} of the matrix is zero, so the order cannot tell x{j + 1} from 1");
            if (nonzero[0] < Rational.Zero)
                throw new GroebnerRefusal(GroebnerCodes.NonWellOrder, $"the first nonzero entry of column {j + 1} is negative, so x{j + 1} < 1 and the powers of x{j + 1} descend forever");
        }
        if (Rank(rows) < n)
            throw new GroebnerRefusal(GroebnerCodes.NonTotalOrder, $"the matrix has rank {Rank(rows)} < {n}, so distinct monomials can compare equal and the order is not total");
        return new MatrixOrder(rows);
    }

    private static int Rank(Rational[,] source)
    {
        var a = (Rational[,])source.Clone();
        int m = a.GetLength(0), n = a.GetLength(1), rank = 0;
        for (var c = 0; c < n && rank < m; c++)
        {
            var pivot = Enumerable.Range(rank, m - rank).FirstOrDefault(r => a[r, c] != Rational.Zero, -1);
            if (pivot < 0) continue;
            for (var k = 0; k < n; k++) (a[rank, k], a[pivot, k]) = (a[pivot, k], a[rank, k]);
            for (var r = rank + 1; r < m; r++)
            {
                var factor = a[r, c] / a[rank, c];
                if (factor == Rational.Zero) continue;
                for (var k = c; k < n; k++) a[r, k] -= factor * a[rank, k];
            }
            rank++;
        }
        return rank;
    }

    internal static int LexCompare(Monomial a, Monomial b, int from, int to)
    {
        for (var i = from; i < to; i++)
            if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
        return 0;
    }

    internal static int RevLexCompare(Monomial a, Monomial b, int from, int to)
    {
        for (var i = to - 1; i >= from; i--)
            if (a[i] != b[i]) return a[i] < b[i] ? 1 : -1;
        return 0;
    }

    internal static int DegreeOf(Monomial a, int from, int to)
    {
        var d = 0;
        for (var i = from; i < to; i++) d += a[i];
        return d;
    }

    private sealed class LexOrder(int variables) : MonomialOrder(variables)
    {
        public override string Name => "lex";
        public override string Rule => "lex: the first variable whose exponents differ decides; the larger exponent is the larger monomial";
        public override int Compare(Monomial? a, Monomial? b) => LexCompare(a!, b!, 0, Variables);
        internal override bool HasRange => true;
        internal override int CompareRange(Monomial a, Monomial b, int from, int to) => LexCompare(a, b, from, to);
    }

    private sealed class GradedOrder(int variables, bool reverse) : MonomialOrder(variables)
    {
        public override string Name => reverse ? "grevlex" : "grlex";
        public override string Rule => reverse
            ? "grevlex: the larger total degree is larger; on a tie, the monomial with the smaller exponent in the last variable where they differ is larger"
            : "grlex: the larger total degree is larger; on a tie, lex decides";
        public override int Compare(Monomial? a, Monomial? b)
        {
            if (a!.Degree != b!.Degree) return a.Degree > b.Degree ? 1 : -1;
            return reverse ? RevLexCompare(a, b, 0, Variables) : LexCompare(a, b, 0, Variables);
        }
        internal override bool HasRange => true;
        internal override int CompareRange(Monomial a, Monomial b, int from, int to)
        {
            int da = DegreeOf(a, from, to), db = DegreeOf(b, from, to);
            if (da != db) return da > db ? 1 : -1;
            return reverse ? RevLexCompare(a, b, from, to) : LexCompare(a, b, from, to);
        }
    }

    private sealed class WeightedOrder(ImmutableArray<Rational> weights, MonomialOrder tiebreak) : MonomialOrder(tiebreak.Variables)
    {
        public override string Name => $"weighted({string.Join(", ", weights)}; {tiebreak.Name})";
        public override string Rule => $"weighted: the larger weighted degree w·α with w = ({string.Join(", ", weights)}) is larger; ties are broken by {tiebreak.Name}";
        public override int Compare(Monomial? a, Monomial? b)
        {
            var wa = Rational.Zero;
            var wb = Rational.Zero;
            for (var i = 0; i < Variables; i++)
            {
                if (a![i] != 0) wa += weights[i] * new Rational(a[i], 1);
                if (b![i] != 0) wb += weights[i] * new Rational(b[i], 1);
            }
            var c = wa.CompareTo(wb);
            return c != 0 ? Math.Sign(c) : tiebreak.Compare(a, b);
        }
    }

    private sealed class BlockOrder(int variables, int k, MonomialOrder first, MonomialOrder second) : MonomialOrder(variables)
    {
        public override string Name => $"block({first.Name} on {k} | {second.Name} on {Variables - k})";
        public override string Rule => $"block: the first {k} variable(s) are compared first by {first.Name}; on a tie the remaining {Variables - k} by {second.Name}, so any monomial with an eliminated variable is larger than every monomial without one";
        public override int Compare(Monomial? a, Monomial? b)
        {
            var c = first.CompareRange(a!, b!, 0, k);
            return c != 0 ? c : second.CompareRange(a!, b!, k, Variables);
        }
    }

    private sealed class MatrixOrder(Rational[,] rows) : MonomialOrder(rows.GetLength(1))
    {
        public override string Name => "matrix(" + string.Join("; ", Enumerable.Range(0, rows.GetLength(0)).Select(i => string.Join(", ", Enumerable.Range(0, Variables).Select(j => rows[i, j])))) + ")";
        public override string Rule => "matrix: the rows of M are weight vectors applied in turn; the first row whose weighted degrees differ decides";
        public override int Compare(Monomial? a, Monomial? b)
        {
            for (var i = 0; i < rows.GetLength(0); i++)
            {
                var d = Rational.Zero;
                for (var j = 0; j < Variables; j++)
                    if (a![j] != b![j]) d += rows[i, j] * new Rational(a[j] - b[j], 1);
                if (d != Rational.Zero) return d > Rational.Zero ? 1 : -1;
            }
            return 0;
        }
    }
}

/// <summary>A recommended order for a task, with its reason. The reason never claims that the other orders fail.</summary>
public sealed record OrderChoice(string Task, string Order, string Reason);

public static class OrderSelection
{
    public static readonly ImmutableArray<string> Tasks = ["elimination", "membership", "equality", "dimension"];

    public static OrderChoice Select(string task) => task switch
    {
        "elimination" => new(task, "lex", "elimination uses lex (or a block order): the elements of a lex basis free of the first k variables form a basis of the k-th elimination ideal"),
        "membership" => new(task, "grevlex", "membership uses grevlex: any monomial order decides membership, and grevlex bases are usually the cheapest to compute"),
        "equality" => new(task, "grevlex", "equality uses grevlex: reduced bases for one fixed order decide equality, and grevlex bases are usually the cheapest to compute"),
        "dimension" => new(task, "grevlex", "dimension uses grevlex: the dimension does not depend on the order, and grevlex bases are usually the cheapest to compute"),
        _ => throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the task must be one of {string.Join(", ", Tasks)}"),
    };
}
