using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Lattices;

/// <summary>A lattice vector with its coefficient vector in the reduced basis and its exact squared norm.</summary>
public sealed record LatticeVector(BigInteger[] Vector, BigInteger[] Coefficients, Rational SquaredNorm);

/// <summary>Shortest-vector result with its optimality certificate (Q15.4 section 1).</summary>
public sealed record ShortestVectors(Rational Minimum, IReadOnlyList<LatticeVector> Minimal, long Nodes, string Certificate);

/// <summary>
/// Q15.4 exact enumeration (Fincke-Pohst with exact rational pruning) over an LLL-reduced basis (Q15.3): shortest
/// vectors with all minimal vectors, all vectors with norm at most a bound (exact counts), exact CVP, and Babai's nearest
/// plane labeled approximate. Positive definiteness is checked exactly (all Cholesky pivots &gt; 0). Exhaustion of the
/// node budget returns "resource-limited", never a truncated list.
/// </summary>
public static class Enumeration
{
    public const long DefaultNodeBudget = 50_000_000;

    private sealed class Quadratic
    {
        public Quadratic(BigInteger[][] basis)
        {
            Basis = basis;
            N = basis.Length;
            var gram = new Rational[N, N];
            for (int i = 0; i < N; i++)
            {
                for (int j = 0; j < N; j++)
                {
                    gram[i, j] = new Rational(IntegerMatrix.Dot(basis[i], basis[j]), 1);
                }
            }

            // Q(x) = sum_i qd_i (x_i + sum_{j>i} qo_ij x_j)^2 (Cohen Alg. 2.7.5).
            Qd = new Rational[N];
            Qo = new Rational[N, N];
            var a = (Rational[,])gram.Clone();
            for (int i = 0; i < N; i++)
            {
                Qd[i] = a[i, i];
                if (Qd[i] <= Rational.Zero)
                {
                    throw new ArgumentException("Gram matrix is not positive definite (pivot " + i + ").");
                }

                for (int j = i + 1; j < N; j++)
                {
                    Qo[i, j] = a[i, j] / Qd[i];
                }

                for (int k = i + 1; k < N; k++)
                {
                    for (int l = k; l < N; l++)
                    {
                        a[k, l] -= Qo[i, k] * a[i, l];
                        a[l, k] = a[k, l];
                    }
                }
            }
        }

        public BigInteger[][] Basis { get; }
        public int N { get; }
        public Rational[] Qd { get; }
        public Rational[,] Qo { get; }
    }

    private static BigInteger ISqrt(BigInteger x)
    {
        if (x.Sign <= 0)
        {
            return BigInteger.Zero;
        }

        BigInteger r = (BigInteger)Math.Sqrt((double)x);
        while (r * r > x)
        {
            r--;
        }

        while ((r + 1) * (r + 1) <= x)
        {
            r++;
        }

        return r;
    }

    private static BigInteger Floor(Rational r) => IntegerMatrix.FloorDiv(r.Numerator, r.Denominator);

    /// <summary>
    /// Enumerates every coefficient vector x != 0 with Q(x - center) &lt;= bound (center in rational basis coordinates),
    /// calling visit(x, value). Returns false if the node budget ran out.
    /// </summary>
    private static bool Enumerate(Quadratic q, Rational[] center, Func<Rational> bound, Action<BigInteger[], Rational> visit, long budget, out long nodes, bool includeZero = false)
    {
        int n = q.N;
        var x = new BigInteger[n];
        long count = 0;
        bool ok = Recurse(n - 1, Rational.Zero);
        nodes = count;
        return ok;

        bool Recurse(int i, Rational partial)
        {
            if (++count > budget)
            {
                return false;
            }

            // u = sum_{j > i} qo_ij (x_j - c_j) - c_i, so the term is qd_i (x_i + u)^2.
            Rational u = -center[i];
            for (int j = i + 1; j < n; j++)
            {
                u += q.Qo[i, j] * (new Rational(x[j], 1) - center[j]);
            }

            Rational remaining = bound() - partial;
            if (remaining < Rational.Zero)
            {
                return true;
            }

            Rational ratio = remaining / q.Qd[i];
            BigInteger s = ISqrt(Floor(ratio));
            BigInteger lo = Floor(-u) - s - 1, hi = Floor(-u) + s + 2;
            for (BigInteger v = lo; v <= hi; v++)
            {
                Rational t = new Rational(v, 1) + u;
                Rational next = partial + (q.Qd[i] * t * t);
                if (next > bound())
                {
                    continue;
                }

                x[i] = v;
                if (i == 0)
                {
                    if (includeZero || x.Any(c => !c.IsZero))
                    {
                        visit((BigInteger[])x.Clone(), next);
                    }
                }
                else if (!Recurse(i - 1, next))
                {
                    return false;
                }
            }

            x[i] = BigInteger.Zero;
            return true;
        }
    }

    /// <summary>
    /// Parallel exhaustive enumeration with a fixed bound: the outermost coefficient's admissible values are split across
    /// worker threads, and each subtree is enumerated independently (same exact pruning as the sequential routine).
    /// <paramref name="visit"/> must be thread-safe. Returns false if any subtree exhausted its share of the budget.
    /// </summary>
    private static bool EnumerateParallel(Quadratic q, Rational bound, Action<BigInteger[], Rational> visit, long budget, out long nodes)
    {
        int n = q.N;
        int top = n - 1;
        Rational ratio = bound / q.Qd[top];
        BigInteger s = ISqrt(Floor(ratio));
        var values = new List<BigInteger>();
        for (BigInteger v = -s - 1; v <= s + 1; v++)
        {
            Rational t = new Rational(v, 1);
            if (q.Qd[top] * t * t <= bound)
            {
                values.Add(v);
            }
        }

        long total = 0;
        bool ok = true;
        long share = Math.Max(1, budget / Math.Max(1, values.Count)) * 4;
        Parallel.ForEach(values, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, v =>
        {
            var x = new BigInteger[n];
            x[top] = v;
            long count = 0;
            Rational partial = q.Qd[top] * new Rational(v, 1) * new Rational(v, 1);
            bool sub = top == 0 ? Leaf(x, partial) : Recurse(top - 1, partial);
            Interlocked.Add(ref total, count);
            if (!sub)
            {
                ok = false;
            }

            bool Leaf(BigInteger[] xs, Rational val)
            {
                if (xs.Any(c => !c.IsZero))
                {
                    visit((BigInteger[])xs.Clone(), val);
                }

                return true;
            }

            bool Recurse(int i, Rational part)
            {
                if (++count > share)
                {
                    return false;
                }

                Rational u = Rational.Zero;
                for (int j = i + 1; j < n; j++)
                {
                    u += q.Qo[i, j] * new Rational(x[j], 1);
                }

                Rational remaining = bound - part;
                if (remaining < Rational.Zero)
                {
                    return true;
                }

                BigInteger sq = ISqrt(Floor(remaining / q.Qd[i]));
                BigInteger lo = Floor(-u) - sq - 1, hi = Floor(-u) + sq + 2;
                for (BigInteger val = lo; val <= hi; val++)
                {
                    Rational tt = new Rational(val, 1) + u;
                    Rational next = part + (q.Qd[i] * tt * tt);
                    if (next > bound)
                    {
                        continue;
                    }

                    x[i] = val;
                    if (i == 0)
                    {
                        Leaf(x, next);
                    }
                    else if (!Recurse(i - 1, next))
                    {
                        return false;
                    }
                }

                x[i] = BigInteger.Zero;
                return true;
            }
        });

        nodes = total;
        return ok;
    }

    /// <summary>Parallel streaming form of <see cref="VisitWithinNorm"/> (fixed bound, thread-safe visitor required).</summary>
    public static ResearchResult<long> VisitWithinNormParallel(BigInteger[][] generators, Rational bound, Action<BigInteger[], Rational> visit, long budget = DefaultNodeBudget)
    {
        ArgumentNullException.ThrowIfNull(visit);
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var q = new Quadratic(red.Basis);
        long count = 0;
        if (!EnumerateParallel(q, bound, (x, val) => { Interlocked.Increment(ref count); visit(Combine(red.Basis, x), val); }, budget, out long nodes))
        {
            return ResearchResult<long>.Limited("Q15.4 parallel enumeration: node budget exhausted");
        }

        return ResearchResult<long>.Exact(count, $"Q15.4 exhaustive parallel enumeration, norm <= {bound}, {nodes} nodes");
    }

    private static BigInteger[] Combine(BigInteger[][] basis, BigInteger[] coeffs)
    {
        var v = new BigInteger[basis[0].Length];
        for (int i = 0; i < basis.Length; i++)
        {
            for (int c = 0; c < v.Length; c++)
            {
                v[c] += coeffs[i] * basis[i][c];
            }
        }

        return v;
    }

    private static Rational Norm(BigInteger[] v) => new(IntegerMatrix.Dot(v, v), 1);

    /// <summary>Exact SVP: the minimum and all minimal vectors (both signs), with an exhaustive-enumeration certificate.</summary>
    public static ResearchResult<ShortestVectors> Shortest(BigInteger[][] generators, long budget = DefaultNodeBudget)
    {
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var q = new Quadratic(red.Basis);
        var zero = Enumerable.Repeat(Rational.Zero, q.N).ToArray();
        Rational best = red.Basis.Select(Norm).Min();
        long total = 0;
        if (!Enumerate(q, zero, () => best, (x, val) => { if (val < best) { best = val; } }, budget, out long n1))
        {
            return ResearchResult<ShortestVectors>.Limited("Q15.4 SVP: node budget exhausted");
        }

        total += n1;
        var minimal = new List<LatticeVector>();
        Rational fixedBound = best;
        if (!Enumerate(q, zero, () => fixedBound, (x, val) => { if (val == fixedBound) { minimal.Add(new LatticeVector(Combine(red.Basis, x), x, val)); } }, budget, out long n2))
        {
            return ResearchResult<ShortestVectors>.Limited("Q15.4 SVP: node budget exhausted while listing minimal vectors");
        }

        total += n2;
        foreach (var lv in minimal)
        {
            if (Norm(lv.Vector) != lv.SquaredNorm)
            {
                throw new InvalidOperationException("Q15.4 verification failed: norm mismatch (release-blocking).");
            }
        }

        return ResearchResult<ShortestVectors>.Exact(new ShortestVectors(best, minimal, total,
                $"exhaustive Fincke-Pohst enumeration within radius^2 = {best} over an LLL-reduced basis ({total} nodes)"),
            "Q15.4 exact SVP");
    }

    /// <summary>
    /// Streaming form of <see cref="WithinNorm"/>: calls <paramref name="visit"/> on every nonzero lattice vector with
    /// squared norm &lt;= bound (both signs) without storing them, and returns the exact count. Memory stays constant.
    /// </summary>
    public static ResearchResult<long> VisitWithinNorm(BigInteger[][] generators, Rational bound, Action<BigInteger[], Rational> visit, long budget = DefaultNodeBudget)
    {
        ArgumentNullException.ThrowIfNull(visit);
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var q = new Quadratic(red.Basis);
        var zero = Enumerable.Repeat(Rational.Zero, q.N).ToArray();
        long count = 0;
        if (!Enumerate(q, zero, () => bound, (x, val) => { count++; visit(Combine(red.Basis, x), val); }, budget, out long nodes))
        {
            return ResearchResult<long>.Limited("Q15.4 norm-bounded enumeration: node budget exhausted");
        }

        return ResearchResult<long>.Exact(count, $"Q15.4 exhaustive streaming enumeration, norm <= {bound}, {nodes} nodes");
    }

    /// <summary>All nonzero lattice vectors with squared norm &lt;= bound (both signs), exact count.</summary>
    public static ResearchResult<IReadOnlyList<LatticeVector>> WithinNorm(BigInteger[][] generators, Rational bound, long budget = DefaultNodeBudget)
    {
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var q = new Quadratic(red.Basis);
        var zero = Enumerable.Repeat(Rational.Zero, q.N).ToArray();
        var found = new List<LatticeVector>();
        if (!Enumerate(q, zero, () => bound, (x, val) => found.Add(new LatticeVector(Combine(red.Basis, x), x, val)), budget, out long nodes))
        {
            return ResearchResult<IReadOnlyList<LatticeVector>>.Limited("Q15.4 norm-bounded enumeration: node budget exhausted");
        }

        return ResearchResult<IReadOnlyList<LatticeVector>>.Exact(found, $"Q15.4 exhaustive enumeration, norm <= {bound}, {nodes} nodes");
    }

    /// <summary>Babai's nearest plane on an LLL-reduced basis: approximate CVP ("candidate"; classical 2^(n/2) factor for delta = 3/4).</summary>
    public static ResearchResult<BigInteger[]> Babai(BigInteger[][] generators, Rational[] target)
    {
        ArgumentNullException.ThrowIfNull(target);
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var b = red.Basis;
        var (mu, norms) = Lll.GramSchmidt(b);
        _ = mu;
        int n = b.Length, m = b[0].Length;
        var star = new Rational[n][];
        for (int i = 0; i < n; i++)
        {
            star[i] = b[i].Select(v => new Rational(v, 1)).ToArray();
            for (int j = 0; j < i; j++)
            {
                for (int c = 0; c < m; c++)
                {
                    star[i][c] -= mu[i, j] * star[j][c];
                }
            }
        }

        var t = (Rational[])target.Clone();
        var result = new BigInteger[m];
        for (int i = n - 1; i >= 0; i--)
        {
            Rational dot = Rational.Zero;
            for (int c = 0; c < m; c++)
            {
                dot += t[c] * star[i][c];
            }

            Rational ratio = dot / norms[i];
            BigInteger coeff = IntegerMatrix.RoundDiv(ratio.Numerator, ratio.Denominator);
            for (int c = 0; c < m; c++)
            {
                t[c] -= new Rational(coeff * b[i][c], 1);
                result[c] += coeff * b[i][c];
            }
        }

        return new ResearchResult<BigInteger[]>(result, ResearchStatus.Heuristic, "Q15.4 Babai nearest plane (approximate CVP, candidate)", Array.Empty<string>());
    }

    /// <summary>
    /// Exact CVP for a target in the rational span: Babai gives an upper bound, then every lattice vector within that
    /// distance is enumerated around the target's basis coordinates; returns all closest vectors.
    /// </summary>
    public static ResearchResult<(Rational Distance2, IReadOnlyList<BigInteger[]> Closest)> Closest(BigInteger[][] generators, Rational[] target, long budget = DefaultNodeBudget)
    {
        ArgumentNullException.ThrowIfNull(target);
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        var b = red.Basis;
        int n = b.Length, m = b[0].Length;
        var q = new Quadratic(b);

        // Basis coordinates of the projection: solve G c = B t.
        var gram = new Rational[n][];
        var rhs = new Rational[n];
        for (int i = 0; i < n; i++)
        {
            gram[i] = Enumerable.Range(0, n).Select(j => new Rational(IntegerMatrix.Dot(b[i], b[j]), 1)).ToArray();
            Rational s = Rational.Zero;
            for (int c = 0; c < m; c++)
            {
                s += new Rational(b[i][c], 1) * target[c];
            }

            rhs[i] = s;
        }

        var sol = new LinearAlgebra.ExactMatrix(n, n, gram.SelectMany(r => r)).Solve(rhs);
        Rational[] center = sol.Particular.ToArray();
        var proj = Enumerable.Repeat(Rational.Zero, m).ToArray();
        for (int i = 0; i < n; i++)
        {
            for (int c = 0; c < m; c++)
            {
                proj[c] += center[i] * new Rational(b[i][c], 1);
            }
        }

        Rational offset = Rational.Zero;
        for (int c = 0; c < m; c++)
        {
            Rational d = target[c] - proj[c];
            offset += d * d;
        }

        BigInteger[] babai = Babai(generators, target).Value!;
        Rational best = Rational.Zero;
        for (int c = 0; c < m; c++)
        {
            Rational d = new Rational(babai[c], 1) - target[c];
            best += d * d;
        }

        Rational inner = best - offset;
        var closest = new List<BigInteger[]>();
        Rational current = inner;
        if (!Enumerate(q, center, () => current, (x, val) =>
            {
                if (val < current)
                {
                    current = val;
                    closest.Clear();
                }

                if (val == current)
                {
                    closest.Add(Combine(b, x));
                }
            }, budget, out _, includeZero: true))
        {
            return ResearchResult<(Rational, IReadOnlyList<BigInteger[]>)>.Limited("Q15.4 CVP: node budget exhausted");
        }

        return ResearchResult<(Rational, IReadOnlyList<BigInteger[]>)>.Exact((current + offset, closest), "Q15.4 exact CVP by enumeration within the Babai radius");
    }
}
