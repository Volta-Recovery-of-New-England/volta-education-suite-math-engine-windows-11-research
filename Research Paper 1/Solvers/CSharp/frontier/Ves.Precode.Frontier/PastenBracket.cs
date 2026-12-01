using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.R10;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 bracket certifier for hard triples (7-9 primes), combining theory and search:
/// lower bound LB = ceil(nu c / (R sigma)) from Laniewski-Muller Corollary 4.3 (and, for a = 1 and c = q^k, Proposition
/// 5.2), valid for every independent derivation; then a time-limited box enumeration starting at max-norm LB.
///   * a derivation of max-norm LB is found  =&gt; min = LB, certified by the theorem (search stops at once);
///   * the box at the final bound is exhausted =&gt; min certified by exhaustive search above LB;
///   * time runs out                           =&gt; bracket LB &lt;= min &lt;= UB, UB a "candidate" (not certified).
/// </summary>
internal static class PastenBracket
{
    public static void Run(string[] args)
    {
        double minutes = args.Length > 0 ? double.Parse(args[0], CultureInfo.InvariantCulture) : 10;
        var triples = args.Skip(1).Select(s => s.Split('+')).Select(p => (BigInteger.Parse(p[0], CultureInfo.InvariantCulture), BigInteger.Parse(p[1], CultureInfo.InvariantCulture))).ToList();
        Console.WriteLine($"R10.6 bracket certifier: {triples.Count} triples, {minutes} min each, all cores per triple");
        foreach (var (a, b) in triples)
        {
            var t = new PastenTriple(a, b);
            var sw = Stopwatch.StartNew();
            string line = Certify(t, TimeSpan.FromMinutes(minutes));
            Console.WriteLine($"  {a} + {b} = {t.C}: X = {t.Quality:F4}, primes {t.Primes.Count}; {line}; {sw.Elapsed.TotalSeconds:F0} s");
        }
    }

    public static BigInteger LowerBound(PastenTriple t, out string how)
    {
        BigInteger a = t.A, b = t.B, c = t.C, rad = t.Radical;
        BigInteger ga = PastenVerify.G(a), gb = PastenVerify.G(b), gc = PastenVerify.G(c);
        BigInteger delta = BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(c * ga * gb, b * ga * gc), a * gb * gc)
                           / BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(ga, gb), gc);
        var nu = new Rational(rad * delta, a * b * c);
        Rational sigma = PastenVerify.Min(PastenVerify.Min(PastenVerify.S(a * b), new Rational(c, b) * PastenVerify.S(a * c)), new Rational(c, a) * PastenVerify.S(b * c));
        Rational q = nu * new Rational(c, 1) / (new Rational(rad, 1) * sigma);
        BigInteger lb = BigInteger.DivRem(q.Numerator, q.Denominator, out BigInteger rem) + (rem.IsZero ? 0 : 1);
        how = "L-M Cor. 4.3";
        if (a.IsOne)
        {
            var fc = Core.BigIntegerFactorizer.Factorize(c).Factors!;
            if (fc.Count == 1)
            {
                var (qp, k) = fc[0];
                BigInteger lb2 = gb / BigInteger.GreatestCommonDivisor(gb, k * BigInteger.Pow(qp, k - 1));
                if (lb2 > lb)
                {
                    lb = lb2;
                    how = "L-M Prop. 5.2";
                }
            }
        }

        return lb;
    }

    private static string Certify(PastenTriple t, TimeSpan limit)
    {
        int r = t.Primes.Count;
        var lin = new BigInteger[r];
        for (int i = 0; i < r; i++)
        {
            BigInteger p = t.Primes[i];
            lin[i] = Term(t.A, p) + Term(t.B, p) - Term(t.C, p);
        }

        var kernel = IntegerLinearAlgebra.Kernel(IntegerMatrix.FromRows(new[] { lin }, r)).Value!.ToArray();
        long lb = (long)LowerBound(t, out string how);
        var clock = Stopwatch.StartNew();

        // Quick upper bound: small integer combinations (coefficients in [-2, 2]) of the LLL-reduced kernel basis.
        var red = Lll.Reduce(kernel).Value!.Basis;
        long ub = long.MaxValue;
        long[]? ubX = null;
        int n = red.Length;
        var coef = new int[n];
        long combos = 1;
        for (int i = 0; i < n; i++)
        {
            combos *= 5;
        }

        for (long code = 1; code < combos; code++)
        {
            long cdx = code;
            for (int i = 0; i < n; i++)
            {
                coef[i] = (int)(cdx % 5) - 2;
                cdx /= 5;
            }

            var x = new long[r];
            for (int i = 0; i < n; i++)
            {
                if (coef[i] != 0)
                {
                    for (int p = 0; p < r; p++)
                    {
                        x[p] += coef[i] * (long)red[i][p];
                    }
                }
            }

            long norm = x.Max(v => Math.Abs(v));
            if (norm > 0 && norm < ub && t.IsAdditive(x) && !t.Wronskian(x).IsZero)
            {
                ub = norm;
                ubX = x;
            }
        }

        if (ubX is not null && ub == lb)
        {
            return $"CERTIFIED minimal norm {ub} = lower bound ({how}), derivation ({string.Join(", ", ubX)}), |W| = {BigInteger.Abs(t.Wronskian(ubX))}";
        }

        long firstBound = ubX is null ? lb : ub;
        for (long m = firstBound; m <= (1L << 40); m *= 2)
        {
            long bound = m;
            bool timedOut = false;
            long[]? bestX = null;
            BigInteger bestW = 0;
            var gate = new object();
            var res = BoxEnumeration.VisitBoxParallel(kernel, () =>
            {
                if (clock.Elapsed > limit)
                {
                    timedOut = true;
                    return 0;   // prunes every remaining branch
                }

                return Volatile.Read(ref bound);
            }, vec =>
            {
                long norm = 0;
                foreach (BigInteger z in vec)
                {
                    norm = Math.Max(norm, (long)BigInteger.Abs(z));
                }

                long[] x = vec.Select(z => (long)z).ToArray();
                if (norm > Volatile.Read(ref bound) || !t.IsAdditive(x))
                {
                    return;
                }

                BigInteger w = t.Wronskian(x);
                if (w.IsZero)
                {
                    return;
                }

                lock (gate)
                {
                    if (norm <= bound)
                    {
                        bestX = x;
                        bestW = w;
                        // A derivation at the theoretical lower bound is minimal: stop the search (bound 0 prunes all).
                        Volatile.Write(ref bound, norm == lb ? 0 : norm - 1);
                    }
                }
            });
            string deriv = bestX is null ? string.Empty : $", derivation ({string.Join(", ", bestX)}), |W| = {BigInteger.Abs(bestW)}";
            if (bestX is not null)
            {
                long best = bound == 0 ? lb : bound + 1;
                if (best == lb)
                {
                    return $"CERTIFIED minimal norm {best} = lower bound ({how}){deriv}";
                }

                return timedOut || !res.HasValue
                    ? $"BRACKET {lb} <= min <= {best} (lower bound {how}; upper bound is a candidate, search not exhausted){deriv}"
                    : $"CERTIFIED minimal norm {best} (exhaustive box search above the lower bound {lb} ({how})){deriv}";
            }

            if (timedOut || !res.HasValue)
            {
                return ubX is not null
                    ? $"BRACKET {lb} <= min <= {ub} (lower bound {how}; upper bound a candidate from basis combinations, search not exhausted), derivation ({string.Join(", ", ubX)})"
                    : $"BRACKET {lb} <= min (no derivation found within the time limit; box bound reached {m})";
            }
        }

        return "no result";
    }

    private static BigInteger Term(BigInteger n, BigInteger p)
    {
        int v = 0;
        BigInteger m = n;
        while ((m % p).IsZero)
        {
            m /= p;
            v++;
        }

        return n * v / p;
    }
}
