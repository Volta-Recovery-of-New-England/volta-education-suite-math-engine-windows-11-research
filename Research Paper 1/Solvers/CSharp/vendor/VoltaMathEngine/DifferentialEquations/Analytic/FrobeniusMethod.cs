using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// y = u^BaseExponent · Σ_j (ln u)^j · Σ_m Coefficients[j][m]·u^m, in the local coordinate u (x − x0, or 1/x at infinity).
/// </summary>
internal sealed record LogSeriesSolution(Rational BaseExponent, ImmutableArray<ImmutableArray<Rational>> Coefficients)
{
    internal int MaxLogPower
    {
        get
        {
            for (var j = Coefficients.Length - 1; j >= 0; j--)
                if (Coefficients[j].Any(c => c != Rational.Zero)) return j;
            return 0;
        }
    }

    /// <summary>The smallest (offset, log power) pair carrying a nonzero coefficient, ordered by offset then log power; null for the zero solution.</summary>
    internal (int Offset, int LogPower)? Leading
    {
        get
        {
            var length = Coefficients.Length == 0 ? 0 : Coefficients[0].Length;
            for (var m = 0; m < length; m++)
                for (var j = 0; j < Coefficients.Length; j++)
                    if (Coefficients[j][m] != Rational.Zero) return (m, j);
            return null;
        }
    }
}

internal sealed record FrobeniusResult(
    bool Succeeded,
    string? Refusal,
    SingularLocation Location,
    int Order,
    int TruncationOrder,
    ImmutableArray<IndicialExponent> Exponents,
    ImmutableArray<LogSeriesSolution> Solutions,
    bool AnyLogarithm,
    bool ResidualVerified,
    AmpStatus Status);

/// <summary>
/// The Frobenius method at a regular singular (or ordinary) point with rational indicial roots, including the resonant and repeated cases.
/// Logarithmic solutions come from expanding the recurrence in the exponent offset δ with the starting coefficient scaled by δ^ν, where ν counts
/// the indicial roots at or above the chosen one; the δ-coefficients that the scaled residual leaves annihilated are solutions, and an independent
/// set of exactly ν of them is selected per integer-spaced class of roots. The result is then re-substituted into the equation.
/// </summary>
internal static class FrobeniusMethod
{
    internal static FrobeniusResult AtPoint(LinearOde ode, Rational x0, int truncationOrder) =>
        SolveLocal(ode.ShiftTo(x0), SingularLocation.Finite(x0), truncationOrder);

    internal static FrobeniusResult AtInfinity(LinearOde ode, int truncationOrder) =>
        SolveLocal(ode.AtInfinity(), SingularLocation.Infinity, truncationOrder);

    private static FrobeniusResult Refused(SingularLocation location, int order, int truncation, string reason) =>
        new(false, reason, location, order, truncation, [], [], false, false, AmpStatus.Formal);

    private static FrobeniusResult SolveLocal(LinearOde local, SingularLocation location, int truncation)
    {
        var n = local.Order;
        if (truncation < 1) throw new ArgumentOutOfRangeException(nameof(truncation));
        var classification = SingularPointClassifier.AtPoint(local, Rational.Zero);
        if (classification.Kind == SingularPointKind.IrregularSingular)
            return Refused(location, n, truncation, "The point is an irregular singular point; the Frobenius method does not apply.");
        if (classification.NonrationalExponentFactors.Length > 0 || classification.Exponents.Sum(e => e.Multiplicity) != n)
            return Refused(location, n, truncation, "The indicial polynomial has roots that are not rational; they are not computed here.");

        var indicial = classification.IndicialPolynomial!;
        var qSeries = new Rational[n + 1][];
        for (var i = 0; i <= n; i++)
        {
            if (i == 0) { qSeries[0] = new Rational[truncation + 1]; qSeries[0][0] = Rational.One; for (var k = 1; k <= truncation; k++) qSeries[0][k] = Rational.Zero; continue; }
            var f = local.P(i) * RFunc.FromPoly(MonomialX(i));
            qSeries[i] = SeriesOf(f, truncation);
        }
        var operatorAt = new RPoly[truncation + 1];
        for (var k = 0; k <= truncation; k++)
        {
            var sum = RPoly.Zero;
            for (var i = 0; i <= n; i++)
                if (qSeries[i][k] != Rational.Zero) sum = sum.Add(SingularPointClassifier.FallingFactorial(n - i).Scale(qSeries[i][k]));
            operatorAt[k] = sum;
        }

        var (polynomials, _) = local.ToPolynomial();
        var sigma = Valuation(polynomials[n]);
        var solutions = new List<LogSeriesSolution>();
        foreach (var group in classification.Exponents.GroupBy(e => e.Value - Floor(e.Value)).OrderBy(g => g.Key))
        {
            var roots = group.OrderBy(e => e.Value).ToList();
            var minimal = roots[0].Value;
            var needed = roots.Sum(r => r.Multiplicity);
            var span = (int)(roots[^1].Value - minimal).Numerator;
            var m = Math.Max(truncation, span + 1);
            var pool = new List<Rational[][]>();
            for (var index = roots.Count - 1; index >= 0; index--)
            {
                var offset = (int)(roots[index].Value - minimal).Numerator;
                var above = roots.Skip(index).Sum(r => r.Multiplicity);
                AddCandidates(pool, indicial, operatorAt, roots[index].Value, offset, above, roots[index].Multiplicity, m);
            }
            var chosen = SelectIndependent(pool, needed);
            if (chosen.Count != needed)
                return Refused(location, n, truncation, "The Frobenius construction did not yield the required number of independent solutions for an exponent class.");
            foreach (var coefficients in chosen)
                solutions.Add(new LogSeriesSolution(minimal, [.. coefficients.Select(row => ImmutableArray.Create(row))]));
            if (m > truncation) truncation = m;
        }

        var verified = solutions.All(s => ResidualVanishes(polynomials, s, sigma));
        var anyLog = solutions.Any(s => s.MaxLogPower > 0);
        return new(true, null, location, n, truncation, classification.Exponents, [.. solutions], anyLog, verified, AmpStatus.Certified);
    }

    private static void AddCandidates(List<Rational[][]> pool, RPoly indicial, RPoly[] operatorAt, Rational baseExponent, int offset, int above, int multiplicity, int truncation)
    {
        var depth = above + multiplicity;      // K: the number of δ-coefficients the scaled residual annihilates
        var width = depth + above + 1;         // working precision in δ
        var last = truncation - offset;
        var c = new Rational[last + 1][];
        c[0] = Zeros(width);
        c[0][above] = Rational.One;
        for (var step = 1; step <= last; step++)
        {
            var numerator = Zeros(width);
            for (var k = 1; k <= step; k++)
            {
                var shifted = RationalFunctionTools.TaylorShift(operatorAt[k], baseExponent + new Rational(step - k, 1));
                var product = Multiply(shifted, c[step - k], width);
                for (var i = 0; i < width; i++) numerator[i] -= product[i];
            }
            var rho = RationalFunctionTools.TaylorShift(indicial, baseExponent + new Rational(step, 1));
            var valuation = 0;
            while (rho[valuation] == Rational.Zero) valuation++;
            var unit = new Rational[width];
            for (var i = 0; i < width; i++) unit[i] = i + valuation <= rho.Degree ? rho[i + valuation] : Rational.Zero;
            var shiftedDown = Zeros(width);
            for (var i = 0; i + valuation < width; i++) shiftedDown[i] = numerator[i + valuation];
            c[step] = SeriesMultiply(shiftedDown, SeriesInverse(unit, width), width);
        }
        for (var k = 0; k < depth; k++)
        {
            var rows = new Rational[k + 1][];
            for (var j = 0; j <= k; j++)
            {
                var jFactorial = Rational.One;
                for (var t = 2; t <= j; t++) jFactorial *= new Rational(t, 1);
                rows[j] = Zeros(truncation + 1);
                for (var step = 0; step <= last; step++) rows[j][offset + step] = c[step][k - j] / jFactorial;
            }
            pool.Add(rows);
        }
    }

    /// <summary>Picks a maximal linearly independent subset, in pool order, of candidate log-series by Gaussian elimination.</summary>
    private static List<Rational[][]> SelectIndependent(List<Rational[][]> pool, int needed)
    {
        var rowCount = pool.Count == 0 ? 0 : pool.Max(c => c.Length);
        var padded = pool.Select(candidate =>
        {
            var width = candidate[0].Length;
            var rows = new Rational[rowCount][];
            for (var j = 0; j < rowCount; j++) rows[j] = j < candidate.Length ? candidate[j] : Zeros(width);
            return rows;
        }).ToList();
        var chosen = new List<Rational[][]>();
        var basis = new List<(int Pivot, Rational[] Vector)>();
        foreach (var candidate in padded)
        {
            if (chosen.Count == needed) break;
            var vector = candidate.SelectMany(row => row).ToArray();
            foreach (var (pivot, b) in basis)
            {
                var factor = vector[pivot];
                if (factor == Rational.Zero) continue;
                for (var i = 0; i < vector.Length; i++) vector[i] -= factor * b[i];
            }
            var first = Array.FindIndex(vector, v => v != Rational.Zero);
            if (first < 0) continue;
            var scale = Rational.One / vector[first];
            for (var i = 0; i < vector.Length; i++) vector[i] *= scale;
            for (var k = 0; k < basis.Count; k++)
            {
                var factor = basis[k].Vector[first];
                if (factor == Rational.Zero) continue;
                for (var i = 0; i < vector.Length; i++) basis[k].Vector[i] -= factor * vector[i];
            }
            basis.Add((first, vector));
            chosen.Add(candidate);
        }
        return chosen;
    }

    /// <summary>Substitutes the log-series into Σ A_j(u)·y^(j) and requires every coefficient up to the validity bound to vanish.</summary>
    private static bool ResidualVanishes(RPoly[] a, LogSeriesSolution solution, int sigma)
    {
        var n = a.Length - 1;
        var rows = solution.Coefficients.Length;
        var length = rows == 0 ? 0 : solution.Coefficients[0].Length;
        var residual = new Dictionary<(int Offset, int Log), Rational>();
        var term = new Dictionary<(int Offset, int Log), Rational>();
        for (var j = 0; j < rows; j++)
            for (var m = 0; m < length; m++)
                if (solution.Coefficients[j][m] != Rational.Zero) term[(m, j)] = solution.Coefficients[j][m];
        for (var order = 0; order <= n; order++)
        {
            foreach (var ((offset, log), coefficient) in term)
                for (var d = 0; d <= a[order].Degree; d++)
                {
                    if (a[order][d] == Rational.Zero) continue;
                    var key = (offset + d, log);
                    residual[key] = (residual.TryGetValue(key, out var existing) ? existing : Rational.Zero) + a[order][d] * coefficient;
                }
            if (order == n) break;
            var next = new Dictionary<(int Offset, int Log), Rational>();
            foreach (var ((offset, log), coefficient) in term)
            {
                var exponent = solution.BaseExponent + new Rational(offset, 1);
                Add(next, (offset - 1, log), coefficient * exponent);
                if (log > 0) Add(next, (offset - 1, log - 1), coefficient * new Rational(log, 1));
            }
            term = next;
        }
        var bound = length - 1 + sigma - n;
        return residual.All(kv => kv.Value == Rational.Zero || kv.Key.Offset > bound);
    }

    private static void Add(Dictionary<(int Offset, int Log), Rational> map, (int Offset, int Log) key, Rational value) =>
        map[key] = (map.TryGetValue(key, out var existing) ? existing : Rational.Zero) + value;

    private static int Valuation(RPoly p)
    {
        var v = 0;
        while (v <= p.Degree && p[v] == Rational.Zero) v++;
        return v;
    }

    private static Rational Floor(Rational r)
    {
        var q = System.Numerics.BigInteger.DivRem(r.Numerator, r.Denominator, out var remainder);
        if (remainder.Sign < 0) q -= 1;
        return new Rational(q, System.Numerics.BigInteger.One);
    }

    private static RPoly MonomialX(int k)
    {
        var c = new Rational[k + 1];
        for (var i = 0; i < k; i++) c[i] = Rational.Zero;
        c[k] = Rational.One;
        return new RPoly(c);
    }

    private static Rational[] Zeros(int length)
    {
        var z = new Rational[length];
        Array.Fill(z, Rational.Zero);
        return z;
    }

    private static Rational[] SeriesOf(RFunc f, int order)
    {
        var s = new Rational[order + 1];
        for (var k = 0; k <= order; k++)
        {
            var sum = k <= f.Num.Degree ? f.Num[k] : Rational.Zero;
            for (var l = 1; l <= k && l <= f.Den.Degree; l++) sum -= f.Den[l] * s[k - l];
            s[k] = sum / f.Den[0];
        }
        return s;
    }

    private static Rational[] SeriesInverse(Rational[] a, int width)
    {
        var inverse = new Rational[width];
        inverse[0] = Rational.One / a[0];
        for (var k = 1; k < width; k++)
        {
            var sum = Rational.Zero;
            for (var l = 1; l <= k; l++) sum += a[l] * inverse[k - l];
            inverse[k] = -sum / a[0];
        }
        return inverse;
    }

    private static Rational[] SeriesMultiply(Rational[] a, Rational[] b, int width)
    {
        var result = Zeros(width);
        for (var i = 0; i < width; i++)
        {
            if (a[i] == Rational.Zero) continue;
            for (var j = 0; i + j < width; j++) result[i + j] += a[i] * b[j];
        }
        return result;
    }

    private static Rational[] Multiply(RPoly p, Rational[] series, int width)
    {
        var result = Zeros(width);
        for (var i = 0; i <= p.Degree; i++)
        {
            if (p[i] == Rational.Zero) continue;
            for (var j = 0; i + j < width; j++) result[i + j] += p[i] * series[j];
        }
        return result;
    }
}
