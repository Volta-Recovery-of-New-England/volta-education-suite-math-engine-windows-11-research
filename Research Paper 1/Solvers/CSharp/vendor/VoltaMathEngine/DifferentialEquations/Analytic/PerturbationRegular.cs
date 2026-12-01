using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// The regular expansion y = Σ ε^k y_k of L y + ε f(y, y′) = 0 for a constant-coefficient operator L of order one or two, with y(0) and y′(0) fixed.
/// </summary>
internal sealed record PerturbationRegularResult(
    IReadOnlyList<PerturbationExpPoly> Terms,
    int Order,
    AmpStatus Status,
    PerturbationResidual? Residual,
    PerturbationSecular? Secular,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static PerturbationRegularResult Refuse(string reason, IReadOnlyList<string>? derivation = null) =>
        new([], 0, AmpStatus.Formal, null, null, reason, derivation ?? []);

    /// <summary>The truncated expansion Σ_{k≤N} ε^k y_k(t) in double precision.</summary>
    internal double Evaluate(double epsilon, double t)
    {
        var total = 0.0;
        var power = 1.0;
        foreach (var term in Terms)
        {
            total += power * term.EvaluateReal(t);
            power *= epsilon;
        }
        return total;
    }
}

internal static class PerturbationRegular
{
    /// <summary>Highest order the hierarchy is carried to; expression size grows quickly in the order.</summary>
    internal const int MaximumOrder = 8;

    /// <summary>
    /// Solves the hierarchy L y_0 = 0, L y_k = −[ε^(k−1)] f(y, y′) with y_0(0) = value, y_0′(0) = slope and y_k(0) = y_k′(0) = 0 for k ≥ 1, each exactly.
    /// Secular growth, a correction that outgrows the leading term as t grows, is detected and reported with the method that removes it.
    /// </summary>
    internal static PerturbationRegularResult Solve(PerturbationLinearOperator op, PerturbationNonlinearity f, Rational value, Rational slope, int order)
    {
        if (order < 0 || order > MaximumOrder) return PerturbationRegularResult.Refuse("unsupported:order-outside-cap");
        if (op.Order == 0) return PerturbationRegularResult.Refuse("unsupported:operator-has-no-homogeneous-solutions");
        var derivation = new List<string> { "ansatz: y = sum_k eps^k y_k(t), equation L y + eps f(y, y') = 0" };
        var terms = new List<PerturbationExpPoly>();
        var dterms = new List<PerturbationExpPoly>();

        var first = op.Solve(PerturbationExpPoly.Zero, PerturbationGaussian.Of(value), PerturbationGaussian.Of(slope), out var reason);
        if (first is null) return PerturbationRegularResult.Refuse(reason, derivation);
        terms.Add(first);
        dterms.Add(first.Derivative());
        derivation.Add("order 0: L y_0 = 0 with the stated initial data");

        PerturbationSecular? secular = null;
        var leading = first.Growth();
        for (var n = 1; n <= order; n++)
        {
            var f_n = PerturbationSeries.Evaluate(f, [.. terms], [.. dterms], n)[n - 1];
            var next = op.Solve(f_n.Negate(), PerturbationGaussian.Zero, PerturbationGaussian.Zero, out reason);
            if (next is null) return PerturbationRegularResult.Refuse(reason, derivation);
            terms.Add(next);
            dterms.Add(next.Derivative());
            derivation.Add($"order {n}: L y_{n} = -[eps^{n - 1}] f(y, y') with zero initial data");
            if (secular is null && next.Growth() is { } g && leading is { } g0 && PerturbationExpPoly.CompareGrowth(g, g0) > 0)
            {
                var description = $"y_{n} grows like t^{g.Degree}*exp({g.Exponent}*t) against t^{g0.Degree}*exp({g0.Exponent}*t) in y_0";
                var method = Recommend(op, f, first, value, slope);
                secular = new(n, description, method);
                derivation.Add($"secular growth at order {n}: {description}; recommended method {method}");
            }
        }

        return new(terms, order, AmpStatus.Formal, CheckResidual(op, f, terms, order), secular, null, derivation);
    }

    private static PerturbationMethod Recommend(PerturbationLinearOperator op, PerturbationNonlinearity f, PerturbationExpPoly leading, Rational value, Rational slope)
    {
        if (!leading.Oscillates) return PerturbationMethod.MultipleScales;
        var unitOscillator = op.P2 == Rational.One && op.P1 == Rational.Zero && op.P0 == Rational.One && slope == Rational.Zero && value != Rational.Zero;
        if (unitOscillator && PerturbationOscillator.PoincareLindstedt(f, value, 1).Refusal is null) return PerturbationMethod.PoincareLindstedt;
        return PerturbationMethod.MultipleScales;
    }

    /// <summary>
    /// Substitutes the truncated expansion into the equation exactly. The coefficient of ε^m is L y_m + [ε^(m−1)] f; the residual is O(ε^(N+1)) when
    /// every coefficient through ε^N vanishes identically.
    /// </summary>
    internal static PerturbationResidual CheckResidual(PerturbationLinearOperator op, PerturbationNonlinearity f, IReadOnlyList<PerturbationExpPoly> terms, int order)
    {
        var dterms = terms.Select(t => t.Derivative()).ToList();
        var nonlinear = PerturbationSeries.Evaluate(f, [.. terms], [.. dterms], order + 1);
        var vanishes = -1;
        int? leading = null;
        for (var m = 0; m <= order + 1; m++)
        {
            var coefficient = m <= order ? op.Apply(terms[m]) : PerturbationExpPoly.Zero;
            if (m >= 1) coefficient = coefficient.Add(nonlinear[m - 1]);
            if (coefficient.IsZero)
            {
                if (leading is null) vanishes = m;
                continue;
            }
            leading ??= m;
        }
        return new(vanishes, leading, true);
    }
}
