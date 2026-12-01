using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// Power-series solutions at an ordinary point. <see cref="Basis"/>[i][k] is the coefficient of (x − center)^k of the solution with
/// y^(j)(center)/j! = δ_ij. A null <see cref="RadiusLowerBound"/> means the equation has no finite singular point, so every series is entire.
/// </summary>
internal sealed record OrdinaryPointSeriesResult(
    bool Succeeded,
    string? Refusal,
    Rational Center,
    int Order,
    int TruncationOrder,
    ImmutableArray<ImmutableArray<Rational>> Basis,
    Rational? RadiusLowerBound,
    bool ResidualVerified,
    AmpStatus Status);

internal static class OrdinaryPointSeries
{
    /// <summary>Computes the n basis series through degree <paramref name="truncationOrder"/> (inclusive) exactly, then re-checks them against the equation.</summary>
    internal static OrdinaryPointSeriesResult Solve(LinearOde ode, Rational center, int truncationOrder)
    {
        var n = ode.Order;
        if (truncationOrder < n) throw new ArgumentOutOfRangeException(nameof(truncationOrder), "The truncation order must be at least the equation order.");
        var classification = SingularPointClassifier.AtPoint(ode, center);
        if (classification.Kind != SingularPointKind.Ordinary)
            return Refused(center, n, truncationOrder, $"The point is {classification.Kind}, not ordinary; a Taylor series solution is not guaranteed.");

        var (a, _) = ode.ShiftTo(center).ToPolynomial();
        if (a[n].Evaluate(Rational.Zero) == Rational.Zero)
            return Refused(center, n, truncationOrder, "The leading coefficient vanishes at the center.");

        var basis = new List<ImmutableArray<Rational>>();
        for (var i = 0; i < n; i++) basis.Add(Series(a, i, truncationOrder));
        var verified = basis.All(s => ResidualVanishes(a, s, truncationOrder));
        return new(true, null, center, n, truncationOrder, [.. basis], RadiusLowerBound(ode, center), verified, AmpStatus.Certified);
    }

    /// <summary>The solution with prescribed Taylor coefficients y^(j)(center)/j! = initial[j], as a combination of the basis.</summary>
    internal static ImmutableArray<Rational> WithInitialCoefficients(OrdinaryPointSeriesResult result, IReadOnlyList<Rational> initial)
    {
        if (!result.Succeeded) throw new InvalidOperationException("The series computation was refused.");
        if (initial.Count != result.Order) throw new ArgumentException("One initial coefficient per derivative order is required.", nameof(initial));
        var combined = new Rational[result.TruncationOrder + 1];
        for (var k = 0; k < combined.Length; k++)
        {
            var sum = Rational.Zero;
            for (var i = 0; i < result.Order; i++) sum += initial[i] * result.Basis[i][k];
            combined[k] = sum;
        }
        return [.. combined];
    }

    /// <summary>The partial sum of a coefficient list at x − center = h, exactly.</summary>
    internal static Rational EvaluatePartialSum(IReadOnlyList<Rational> coefficients, Rational h)
    {
        var sum = Rational.Zero;
        for (var k = coefficients.Count - 1; k >= 0; k--) sum = sum * h + coefficients[k];
        return sum;
    }

    private static OrdinaryPointSeriesResult Refused(Rational center, int order, int truncation, string reason) =>
        new(false, reason, center, order, truncation, [], null, false, AmpStatus.Formal);

    private static ImmutableArray<Rational> Series(RPoly[] a, int basisIndex, int truncation)
    {
        var n = a.Length - 1;
        var c = new Rational[truncation + 1];
        for (var k = 0; k <= truncation; k++) c[k] = k < n ? (k == basisIndex ? Rational.One : Rational.Zero) : Rational.Zero;
        var lead0 = a[n][0];
        for (var m = 0; m + n <= truncation; m++)
        {
            // Coefficient of u^m in Σ_j A_j(u)·y^(j)(u), solved for the highest-index coefficient c[m+n].
            var sum = Rational.Zero;
            for (var j = 0; j <= n; j++)
            {
                for (var d = 0; d <= a[j].Degree && d <= m; d++)
                {
                    if (j == n && d == 0) continue;
                    var coefficient = a[j][d];
                    if (coefficient == Rational.Zero) continue;
                    var k = m - d + j;
                    if (k > truncation) continue;
                    sum += coefficient * FallingFactorial(k, j) * c[k];
                }
            }
            c[m + n] = -sum / (lead0 * FallingFactorial(m + n, n));
        }
        return [.. c];
    }

    private static Rational FallingFactorial(int k, int j)
    {
        var result = Rational.One;
        for (var i = 0; i < j; i++) result *= new Rational(k - i, 1);
        return result;
    }

    /// <summary>Independent check: substitute the truncated series into the operator with polynomial arithmetic and require the low coefficients to vanish.</summary>
    private static bool ResidualVanishes(RPoly[] a, ImmutableArray<Rational> series, int truncation)
    {
        var n = a.Length - 1;
        var y = new RPoly(series);
        var total = RPoly.Zero;
        var derivative = y;
        for (var j = 0; j <= n; j++)
        {
            total = total.Add(a[j].Mul(derivative));
            derivative = derivative.Derivative();
        }
        for (var m = 0; m <= truncation - n; m++)
            if (m <= total.Degree && total[m] != Rational.Zero) return false;
        return true;
    }

    /// <summary>
    /// A certified rational lower bound for the radius of convergence: the distance to the nearest rational singular point, and for every
    /// irreducible factor of higher degree the Cauchy root bound |g(0)| / (|g(0)| + max|g_k|).
    /// </summary>
    internal static Rational? RadiusLowerBound(LinearOde ode, Rational center)
    {
        var (a, _) = ode.ToPolynomial();
        var leading = a[^1];
        if (leading.Degree < 1) return null;
        Rational? best = null;
        var factorization = PolynomialFactoring.Factor(leading);
        foreach (var factor in factorization.Factors.Concat(factorization.Unfactored))
        {
            var g = factor.Poly;
            Rational bound;
            if (g.Degree == 1) bound = Abs(-g[0] / g[1] - center);
            else bound = CauchyRootLowerBound(RationalFunctionTools.TaylorShift(g, center));
            if (best is null || bound < best.Value) best = bound;
        }
        return best;
    }

    private static Rational CauchyRootLowerBound(RPoly g)
    {
        var g0 = Abs(g[0]);
        var max = Rational.Zero;
        for (var k = 1; k <= g.Degree; k++)
            if (Abs(g[k]) > max) max = Abs(g[k]);
        return g0 / (g0 + max);
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;
}
