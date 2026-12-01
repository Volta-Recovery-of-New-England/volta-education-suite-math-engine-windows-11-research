using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.R10;

namespace VoltaMathEngine.NumberTheory.Research.Theory;

/// <summary>
/// l_inf minima of the additive lattice Lambda = {x : lin.x = 0} up to the certified norm M, by the VES:ME Q15.4 box
/// enumeration (exhaustive for the fixed box |x_p| &lt;= M; every leaf rechecked exactly). Records
///   lambda1  = min ||x|| over Lambda \ {0}                       (always &lt;= M),
///   shortW   = whether some vector of norm lambda1 has W != 0,
///   mu1      = min ||x|| over Lambda_0 \ {0} = {W = 0}, if &lt;= M (else "&gt;M"),
///   minIndep = min ||x|| with W != 0 inside the box (must equal M: an independent re-certification).
/// </summary>
public static class Minima
{
    public static string Run(PastenFace face, long m, long budget)
    {
        PastenTriple t = face.Triple;
        int r = t.Primes.Count;
        var kernel = IntegerLinearAlgebra.Kernel(IntegerMatrix.FromRows(new[] { face.Lin }, r)).Value!.ToArray();
        long lambda1 = long.MaxValue, mu1 = long.MaxValue, minIndep = long.MaxValue;
        bool shortW = false;
        var gate = new object();
        var res = BoxEnumeration.VisitBoxParallel(kernel, () => m, vec =>
        {
            long norm = (long)vec.Max(BigInteger.Abs);
            if (norm > m || norm == 0)
            {
                return;
            }

            long[] x = vec.Select(z => (long)z).ToArray();
            if (!t.IsAdditive(x))
            {
                throw new InvalidOperationException("box enumeration returned a non-additive vector");
            }

            bool wz = t.Wronskian(x).IsZero;
            lock (gate)
            {
                if (norm < lambda1)
                {
                    lambda1 = norm;
                    shortW = !wz;
                }
                else if (norm == lambda1 && !wz)
                {
                    shortW = true;
                }

                if (wz)
                {
                    mu1 = Math.Min(mu1, norm);
                }
                else
                {
                    minIndep = Math.Min(minIndep, norm);
                }
            }
        }, budget);
        if (!res.HasValue)
        {
            return "budget\t\t\t\t";
        }

        string S(long v) => v == long.MaxValue ? ">M" : v.ToString(CultureInfo.InvariantCulture);
        return string.Join('\t', "ok", S(lambda1), shortW, S(mu1), S(minIndep), res.Value);
    }
}
