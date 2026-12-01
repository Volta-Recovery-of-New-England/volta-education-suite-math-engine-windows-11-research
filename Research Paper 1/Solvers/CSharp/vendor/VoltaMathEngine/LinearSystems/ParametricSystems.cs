using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearSystems;

/// <summary>The class of a system at a parameter value (or on the roots of an irreducible factor): ranks, and the solution where it exists.</summary>
internal sealed record ParameterCase(
    RPoly Factor,
    Rational? Value,
    int RealRoots,
    int RankA,
    int RankAugmented,
    RatFunc[]? Particular,
    ImmutableArray<RatFunc[]> Nullspace,
    ImmutableArray<int> FreeColumns)
{
    public bool Consistent => RankA == RankAugmented;
}

/// <summary>The case analysis of A(a) x = b(a) in one parameter.</summary>
internal sealed record ParametricReport(
    int Unknowns,
    int GenericRankA,
    int GenericRankAugmented,
    RatFunc[]? GenericParticular,
    ImmutableArray<RatFunc[]> GenericNullspace,
    ImmutableArray<int> GenericFree,
    RatFunc? Determinant,
    RPoly UndefinedAt,
    ImmutableArray<ParameterCase> Cases);

internal static class ParametricSystems
{
    /// <summary>
    /// Fraction-free elimination of [A(a) | b(a)] over Q[a] gives the generic ranks; back-substitution over Q(a) gives the generic solution, which is
    /// checked by substituting it into A(a)x − b(a). Every value where a rank can change is a root of a pivot, so the roots of all pivots (and of the
    /// denominators of the generic solution) are the candidates. Rational roots are classified by exact substitution; any other factor is classified over
    /// Q[a]/(q) by elimination with dynamic splitting, so a factor whose roots behave differently is split rather than assumed irreducible. Values where an
    /// entry is undefined (roots of a denominator of the input) are reported as undefined and not classified.
    /// </summary>
    internal static ParametricReport Analyze(RatFunc[,] a, RatFunc[] b)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        // clear the denominators row by row; the product of their roots is where the system is undefined
        var poly = new RPoly[m, n + 1];
        var undefined = RPoly.One;
        var rowScale = new RPoly[m];
        for (var i = 0; i < m; i++)
        {
            var l = RPoly.One;
            for (var j = 0; j <= n; j++)
            {
                var d = (j < n ? a[i, j] : b[i]).Denominator;
                l = l.Mul(d).DivRem(RPoly.Gcd(l, d)).Quotient.Monic();
            }
            rowScale[i] = l;
            undefined = undefined.Mul(l).DivRem(RPoly.Gcd(undefined, l)).Quotient.Monic();
            for (var j = 0; j <= n; j++)
            {
                var e = j < n ? a[i, j] : b[i];
                poly[i, j] = e.Numerator.Mul(l.DivRem(e.Denominator).Quotient);
                PolynomialRing.Default.CheckSize(poly[i, j]);
            }
        }

        var echelon = FractionFreeElimination.Eliminate(poly, PolynomialRing.Default);
        var pivotsA = echelon.PivotColumns.Where(p => p < n).ToImmutableArray();
        var rankA = pivotsA.Length;
        var rankAb = echelon.Rank;
        var free = Enumerable.Range(0, n).Where(j => !pivotsA.Contains(j)).ToImmutableArray();

        RatFunc? determinant = null;
        if (m == n && n > 0)
        {
            if (rankA < n) determinant = RatFunc.Zero;
            else
            {
                var scale = RPoly.One;
                foreach (var s in rowScale) scale = scale.Mul(s);
                determinant = RatFunc.Of(echelon.Pivots[n - 1].Scale(new Rational(echelon.Sign, 1)), scale);
            }
        }

        RatFunc[]? particular = null;
        var nullspace = ImmutableArray<RatFunc[]>.Empty;
        if (rankA == rankAb)
        {
            var rows = Rows(echelon.Matrix, rankAb, n);
            particular = BackSubstitute(rows, n, pivotsA, -1);
            nullspace = [.. free.Select(f => BackSubstitute(rows, n, pivotsA, f))];
            CheckGeneric(a, b, particular, nullspace);
        }

        // candidates: roots of every pivot, and of the denominators of the generic solution
        var candidate = RPoly.One;
        foreach (var p in echelon.Pivots) candidate = Lcm(candidate, p.Monic());
        if (particular is not null)
            foreach (var v in particular.Concat(nullspace.SelectMany(static x => x))) candidate = Lcm(candidate, v.Denominator);
        candidate = SquareFreePart(candidate);

        var cases = ImmutableArray.CreateBuilder<ParameterCase>();
        if (!candidate.IsConstant)
        {
            var factorization = PolynomialFactoring.Factor(candidate);
            var factors = factorization.Factors.Concat(factorization.Unfactored).Select(static f => f.Poly.Monic()).ToList();
            foreach (var factor in factors)
            {
                // the part of a factor shared with a denominator of the input is where the system is undefined; it is reported with the undefined values
                var shared = RPoly.Gcd(factor, undefined);
                var rest = shared.IsConstant ? factor : factor.DivRem(shared).Quotient.Monic();
                if (rest.IsConstant) continue;
                if (rest.Degree == 1)
                {
                    var t = -rest[0];
                    cases.Add(AtRational(poly, n, rest, t));
                }
                else
                    foreach (var c in AtAlgebraic(poly, n, rest)) cases.Add(c);
            }
        }
        return new(n, rankA, rankAb, particular, nullspace, free, determinant, undefined, [.. cases.OrderBy(static c => c.Factor.Degree).ThenBy(static c => c.Value ?? Rational.Zero)]);
    }

    private static RPoly Lcm(RPoly a, RPoly b)
    {
        if (b.IsZero) return a;
        return a.Mul(b).DivRem(RPoly.Gcd(a, b)).Quotient.Monic();
    }

    internal static RPoly SquareFreePart(RPoly p)
    {
        if (p.IsConstant) return RPoly.One;
        var g = RPoly.Gcd(p, p.Derivative());
        return p.DivRem(g).Quotient.Monic();
    }

    /// <summary>The number of distinct real roots of a square-free polynomial, by Sturm's theorem: sign changes at −∞ minus sign changes at +∞.</summary>
    internal static int RealRootCount(RPoly p)
    {
        if (p.IsConstant) return 0;
        var chain = new List<RPoly> { p, p.Derivative() };
        while (!chain[^1].IsConstant)
        {
            var r = chain[^2].DivRem(chain[^1]).Remainder.Neg();
            if (r.IsZero) break;
            chain.Add(r);
        }
        int Changes(bool positive)
        {
            var signs = chain.Select(q => q.Lead.CompareTo(Rational.Zero) * (positive || q.Degree % 2 == 0 ? 1 : -1)).Where(static s => s != 0).ToList();
            return signs.Zip(signs.Skip(1)).Count(static z => z.First != z.Second);
        }
        return Changes(false) - Changes(true);
    }

    private static RatFunc[,] Rows(RPoly[,] echelon, int rank, int n)
    {
        var rows = new RatFunc[rank, n + 1];
        for (var i = 0; i < rank; i++)
            for (var j = 0; j <= n; j++) rows[i, j] = RatFunc.Of(echelon[i, j]);
        return rows;
    }

    private static RatFunc[] BackSubstitute(RatFunc[,] rows, int n, ImmutableArray<int> pivots, int freeColumn)
    {
        var x = Enumerable.Repeat(RatFunc.Zero, n).ToArray();
        if (freeColumn >= 0) x[freeColumn] = RatFunc.One;
        for (var k = pivots.Length - 1; k >= 0; k--)
        {
            var p = pivots[k];
            var sum = freeColumn >= 0 ? RatFunc.Zero : rows[k, n];
            for (var j = p + 1; j < n; j++)
                if (!rows[k, j].IsZero && !x[j].IsZero) sum = sum.Sub(rows[k, j].Mul(x[j]));
            x[p] = sum.Div(rows[k, p]);
        }
        return x;
    }

    /// <summary>A(a)·x_p − b(a) = 0 and A(a)·v = 0 identically in a.</summary>
    private static void CheckGeneric(RatFunc[,] a, RatFunc[] b, RatFunc[] particular, ImmutableArray<RatFunc[]> nullspace)
    {
        for (var i = 0; i < a.GetLength(0); i++)
        {
            var s = b[i].Neg();
            for (var j = 0; j < a.GetLength(1); j++) s = s.Add(a[i, j].Mul(particular[j]));
            if (!s.IsZero) throw new InvalidOperationException("The generic solution failed its check A(a)·x − b(a) = 0.");
            foreach (var v in nullspace)
            {
                var t = RatFunc.Zero;
                for (var j = 0; j < a.GetLength(1); j++) t = t.Add(a[i, j].Mul(v[j]));
                if (!t.IsZero) throw new InvalidOperationException("A generic nullspace vector failed its check A(a)·v = 0.");
            }
        }
    }

    /// <summary>The class at a rational parameter value: the cleared polynomial rows evaluated there and solved exactly.</summary>
    private static ParameterCase AtRational(RPoly[,] poly, int n, RPoly factor, Rational t)
    {
        var m = poly.GetLength(0);
        var a = new Rational[m, n];
        var b = new Rational[m];
        for (var i = 0; i < m; i++)
        {
            for (var j = 0; j < n; j++) a[i, j] = poly[i, j].Evaluate(t);
            b[i] = poly[i, n].Evaluate(t);
        }
        var s = ExactLinearSolver.Solve(a, b);
        return new(factor, t, 1, s.RankA, s.RankAugmented,
            s.Particular?.Select(RatFunc.Constant).ToArray(), [.. s.NullspaceBasis.Select(v => v.Select(RatFunc.Constant).ToArray())], s.FreeColumns);
    }

    // ---- elimination over Q[a]/(q) with dynamic splitting ------------------------------------------------------------------------------------------

    private sealed class Split(RPoly factor) : Exception("split")
    {
        public RPoly Factor { get; } = factor;
    }

    private static IEnumerable<ParameterCase> AtAlgebraic(RPoly[,] poly, int n, RPoly q)
    {
        var pending = new Stack<RPoly>();
        pending.Push(q);
        var guard = 0;
        while (pending.Count > 0)
        {
            if (++guard > 64) throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, "the classification at the roots of a factor split more than 64 times");
            var current = pending.Pop();
            ParameterCase? result;
            try { result = Classify(poly, n, current); }
            catch (Split s)
            {
                pending.Push(s.Factor);
                pending.Push(current.DivRem(s.Factor).Quotient.Monic());
                continue;
            }
            if (result.Factor.Degree == 1) yield return AtRational(poly, n, result.Factor, -result.Factor[0]);
            else yield return result;
        }
    }

    /// <summary>
    /// Gauss–Jordan elimination of [A | b] over K = Q[a]/(q). Each zero test reduces the entry mod q and takes gcd(entry, q): a constant gcd means the
    /// entry is invertible at every root of q, gcd = q means it vanishes at every root, and anything else splits q (the D5 principle), so the answer is
    /// uniform over the roots of each piece.
    /// </summary>
    private static ParameterCase Classify(RPoly[,] poly, int n, RPoly q)
    {
        if (q.Degree == 1) return new(q, -q[0], 1, 0, 0, null, [], []);
        var m = poly.GetLength(0);
        var a = new RPoly[m, n + 1];
        for (var i = 0; i < m; i++)
            for (var j = 0; j <= n; j++) a[i, j] = Mod(poly[i, j], q);
        var pivots = new List<int>();
        var row = 0;
        for (var col = 0; col <= n && row < m; col++)
        {
            var p = -1;
            for (var i = row; i < m; i++) if (!IsZeroAt(a[i, col], q)) { p = i; break; }
            if (p < 0) continue;
            for (var j = 0; j <= n; j++) (a[p, j], a[row, j]) = (a[row, j], a[p, j]);
            var inverse = Inverse(a[row, col], q);
            for (var j = 0; j <= n; j++) a[row, j] = Mod(a[row, j].Mul(inverse), q);
            for (var i = 0; i < m; i++)
            {
                if (i == row || a[i, col].IsZero) continue;
                var f = a[i, col];
                for (var j = 0; j <= n; j++) a[i, j] = Mod(a[i, j].Sub(f.Mul(a[row, j])), q);
            }
            pivots.Add(col);
            row++;
        }
        var pivotsA = pivots.Where(c => c < n).ToImmutableArray();
        var free = Enumerable.Range(0, n).Where(j => !pivotsA.Contains(j)).ToImmutableArray();
        RatFunc[]? particular = null;
        var basis = ImmutableArray<RatFunc[]>.Empty;
        if (pivotsA.Length == pivots.Count)
        {
            particular = Enumerable.Repeat(RatFunc.Zero, n).ToArray();
            for (var k = 0; k < pivotsA.Length; k++) particular[pivotsA[k]] = RatFunc.Of(a[k, n]);
            basis = [.. free.Select(f =>
            {
                var v = Enumerable.Repeat(RatFunc.Zero, n).ToArray();
                v[f] = RatFunc.One;
                for (var k = 0; k < pivotsA.Length; k++) v[pivotsA[k]] = RatFunc.Of(Mod(a[k, f].Neg(), q));
                return v;
            })];
        }
        return new(q, null, RealRootCount(q), pivotsA.Length, pivots.Count, particular, basis, free);
    }

    private static RPoly Mod(RPoly p, RPoly q) => p.Degree < q.Degree ? p : p.DivRem(q).Remainder;

    private static bool IsZeroAt(RPoly e, RPoly q)
    {
        if (e.IsZero) return true;
        var g = RPoly.Gcd(e, q);
        if (g.IsConstant) return false;
        if (g.Degree == q.Degree) return true;
        throw new Split(g);
    }

    /// <summary>The inverse of e modulo q by the extended Euclidean algorithm; e is coprime to q here.</summary>
    private static RPoly Inverse(RPoly e, RPoly q)
    {
        RPoly r0 = q, r1 = e, s0 = RPoly.Zero, s1 = RPoly.One;
        while (!r1.IsZero)
        {
            var (quotient, remainder) = r0.DivRem(r1);
            (r0, r1) = (r1, remainder);
            (s0, s1) = (s1, s0.Sub(quotient.Mul(s1)));
        }
        // r0 is a nonzero constant c with s0·e ≡ c (mod q)
        return Mod(s0.Scale(Rational.One / r0.Lead), q);
    }
}
