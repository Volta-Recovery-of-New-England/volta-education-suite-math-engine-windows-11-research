using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// The Poincaré–Lindstedt expansion of x″ + x + ε f(x, x′) = 0 with x(0) = A and x′(0) = 0 in the stretched time τ = ωt:
/// x = Σ ε^k x_k(τ) and ω = 1 + Σ ε^k ω_k, with each ω_k fixed by removing the resonant term at order k.
/// </summary>
internal sealed record PerturbationLindstedtResult(
    IReadOnlyList<PerturbationExpPoly> Terms,
    IReadOnlyList<Rational> Frequency,
    int Order,
    AmpStatus Status,
    PerturbationResidual? Residual,
    AsymptoticExpansion? FrequencyExpansion,
    AsymptoticExpansion? PeriodExpansion,
    PerturbationMethod Recommended,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static PerturbationLindstedtResult Refuse(string reason, PerturbationMethod recommended = PerturbationMethod.None, IReadOnlyList<string>? derivation = null) =>
        new([], [], 0, AmpStatus.Formal, null, null, null, recommended, reason, derivation ?? []);

    /// <summary>ω(ε) truncated at the computed order, in double precision.</summary>
    internal double Omega(double epsilon)
    {
        var total = 0.0;
        var power = 1.0;
        foreach (var w in Frequency)
        {
            total += power * w.ToDouble();
            power *= epsilon;
        }
        return total;
    }

    /// <summary>x(t) = Σ ε^k x_k(ω t), in double precision.</summary>
    internal double Evaluate(double epsilon, double t)
    {
        var tau = Omega(epsilon) * t;
        var total = 0.0;
        var power = 1.0;
        foreach (var term in Terms)
        {
            total += power * term.EvaluateReal(tau);
            power *= epsilon;
        }
        return total;
    }
}

internal enum PerturbationAmplitudeBehavior
{
    /// <summary>The first-order amplitude drift is identically zero: a continuum of periodic orbits, amplitude set by the initial data.</summary>
    ConservativeFamily,
    /// <summary>No nonzero amplitude balances the drift and it is negative: the oscillation decays to rest.</summary>
    DecaysToRest,
    /// <summary>No nonzero amplitude balances the drift and it is positive: the amplitude grows beyond the validity of the equation.</summary>
    GrowsWithoutBound,
    /// <summary>At least one positive amplitude balances the drift.</summary>
    LimitCycles,
}

/// <summary>An amplitude at which the slow amplitude drift vanishes.</summary>
internal sealed record PerturbationLimitCycle(
    Rational SquaredAmplitudeLow,
    Rational SquaredAmplitudeHigh,
    AConst? ExactAmplitude,
    double Amplitude,
    bool Stable,
    bool SemiStable,
    Rational? FrequencyShift);

/// <summary>The first-order two-timing result: slow amplitude and phase equations a′ = εR(a), φ′ = εΦ(a) for x ≈ a cos(t + φ).</summary>
internal sealed record PerturbationMultipleScalesResult(
    IReadOnlyList<PerturbationGaussian> ResonantCoefficients,
    RPoly AmplitudeRate,
    RPoly PhaseRate,
    PerturbationAmplitudeBehavior? Behavior,
    IReadOnlyList<PerturbationLimitCycle> LimitCycles,
    AmpStatus Status,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static PerturbationMultipleScalesResult Refuse(string reason) => new([], RPoly.Zero, RPoly.Zero, null, [], AmpStatus.Formal, reason, []);
}

internal static class PerturbationOscillator
{
    internal const int MaximumLindstedtOrder = 6;
    internal const int MaximumNonlinearDegree = 12;
    private const string Direction = "epsilon->0+ (x = 1/epsilon)";

    private static readonly PerturbationGaussian ImaginaryOne = PerturbationGaussian.ImaginaryUnit;

    /// <summary>
    /// Poincaré–Lindstedt for x″ + x + ε f(x, x′) = 0, x(0) = A, x′(0) = 0. At order k the right-hand side is split into its resonant part, the coefficient
    /// of e^{±iτ}, and the rest. The resonant part contains the unknown ω_k linearly in its cosine component, so ω_k removes it. A sine component cannot be
    /// removed by a frequency shift (the oscillator is not conservative at that order) and is reported with multiple scales as the recommendation.
    /// </summary>
    internal static PerturbationLindstedtResult PoincareLindstedt(PerturbationNonlinearity f, Rational amplitude, int order)
    {
        if (order < 1 || order > MaximumLindstedtOrder) return PerturbationLindstedtResult.Refuse("unsupported:order-outside-cap");
        if (amplitude == Rational.Zero) return PerturbationLindstedtResult.Refuse("unsupported:zero-amplitude");
        if (f.TotalDegree > MaximumNonlinearDegree) return PerturbationLindstedtResult.Refuse("unsupported:nonlinearity-degree-outside-cap");
        var derivation = new List<string>
        {
            "ansatz: tau = omega t, x = sum eps^k x_k(tau), omega = 1 + sum eps^k omega_k, with omega^2 x'' + x + eps f(x, omega x') = 0",
            "order 0: x_0 = A cos(tau)",
        };
        var oscillator = new PerturbationLinearOperator(Rational.One, Rational.Zero, Rational.One);
        var x = new List<PerturbationExpPoly> { PerturbationExpPoly.Harmonic(1, PerturbationGaussian.Of(amplitude)) };
        var omega = new List<Rational> { Rational.One };
        var resonance = new PerturbationGaussian(Rational.Zero, Rational.One);

        for (var n = 1; n <= order; n++)
        {
            var omegaWithPlaceholder = omega.Append(Rational.Zero).ToArray();
            var omegaSquared = PowerSeriesToolkit.Multiply(omegaWithPlaceholder, omegaWithPlaceholder, n + 1);
            var xd = x.Select(t => t.Derivative()).ToArray();
            var xdd = xd.Select(t => t.Derivative()).ToArray();
            // The series for omega x' needs omega_0..omega_{n-1} and x_0..x_{n-1}, which are all known.
            var scaledVelocity = Enumerable.Repeat(PerturbationExpPoly.Zero, n).ToArray();
            for (var k = 0; k < n; k++)
                for (var i = 0; i <= k; i++)
                    scaledVelocity[k] = scaledVelocity[k].Add(xd[k - i].Scale(omega[i]));
            var nonlinear = PerturbationSeries.Evaluate(f, [.. x], scaledVelocity, n)[n - 1];
            var rhs = nonlinear.Negate();
            for (var k = 1; k <= n; k++) rhs = rhs.Subtract(xdd[n - k].Scale(omegaSquared[k]));

            // Resonant coefficient of e^{i tau}; the term 2 omega_n x_0 adds omega_n * A to it.
            var c = rhs.Coefficient(resonance, 0);
            if (c.Im != Rational.Zero)
            {
                derivation.Add($"order {n}: resonant coefficient has a nonzero sine component; no frequency shift removes it");
                return PerturbationLindstedtResult.Refuse("unsupported:secular-term-not-removable-by-frequency-shift", PerturbationMethod.MultipleScales, derivation);
            }
            var omegaN = -c.Re / amplitude;
            omega.Add(omegaN);
            rhs = rhs.Add(x[0].Scale(new Rational(2, 1) * omegaN));
            derivation.Add($"order {n}: solvability gives omega_{n} = {omegaN}");
            if (!rhs.Coefficient(resonance, 0).IsZero || !rhs.Coefficient(resonance.Conjugate, 0).IsZero)
                return PerturbationLindstedtResult.Refuse("internal:resonant-term-survived-removal", PerturbationMethod.None, derivation);
            foreach (var lambda in rhs.Terms.Keys)
                if (rhs.Polynomial(lambda).Length > 1)
                    return PerturbationLindstedtResult.Refuse("internal:polynomial-growth-in-forcing", PerturbationMethod.None, derivation);
            var solved = oscillator.Solve(rhs, PerturbationGaussian.Zero, PerturbationGaussian.Zero, out var reason);
            if (solved is null) return PerturbationLindstedtResult.Refuse(reason, PerturbationMethod.None, derivation);
            x.Add(solved);
        }

        var residual = CheckResidual(f, x, omega, order);
        var omegaArray = omega.ToArray();
        var frequency = AsymptoticExpansion.FromInverseSeries(omegaArray, 0, Direction, "Poincare-Lindstedt frequency", RemainderStatus.Formal);
        var reciprocal = PowerSeriesToolkit.Reciprocal(omegaArray, omegaArray.Length)!;
        var period = AsymptoticExpansion.Create(
            reciprocal.Select((r, k) => (new AScale(new Rational(-k, 1), 0), AConst.Pi.Scale(new Rational(2, 1) * r))),
            new AScale(new Rational(-omegaArray.Length, 1), 0), RemainderStatus.Formal, Direction, "Poincare-Lindstedt period");
        return new(x, omega, order, AmpStatus.Formal, residual, frequency, period, PerturbationMethod.None, null, derivation);
    }

    /// <summary>
    /// Substitutes the truncated solution into ω²x″ + x + ε f(x, ωx′) exactly and reports the coefficients of ε that vanish identically.
    /// </summary>
    internal static PerturbationResidual CheckResidual(PerturbationNonlinearity f, IReadOnlyList<PerturbationExpPoly> x, IReadOnlyList<Rational> omega, int order)
    {
        var length = order + 2;
        var omegaFull = omega.ToArray();
        var omegaSquared = PowerSeriesToolkit.Multiply(omegaFull, omegaFull, length);
        var xd = x.Select(t => t.Derivative()).ToArray();
        var xdd = xd.Select(t => t.Derivative()).ToArray();
        var scaledVelocity = Enumerable.Repeat(PerturbationExpPoly.Zero, order + 1).ToArray();
        for (var k = 0; k <= order; k++)
            for (var i = 0; i <= k; i++)
                scaledVelocity[k] = scaledVelocity[k].Add(xd[k - i].Scale(omega[i]));
        var nonlinear = PerturbationSeries.Evaluate(f, [.. x], scaledVelocity, order + 1);
        var vanishes = -1;
        int? leading = null;
        for (var m = 0; m <= order + 1; m++)
        {
            var coefficient = PerturbationExpPoly.Zero;
            for (var k = 0; k <= m; k++)
                if (m - k <= order) coefficient = coefficient.Add(xdd[m - k].Scale(omegaSquared[k]));
            if (m <= order) coefficient = coefficient.Add(x[m]);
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

    /// <summary>
    /// First-order multiple scales for x″ + x + ε f(x, x′) = 0 with fast time T0 and slow time T1 = εT0. With x_0 = A(T1)e^{iT0} + c.c., the order-ε equation is
    /// ∂²x_1/∂T0² + x_1 = −2∂²x_0/∂T0∂T1 − f(x_0, ∂x_0/∂T0), and the coefficient of e^{iT0} must vanish: A′ = (i/2)·[e^{iT0}] f(x_0, ∂x_0/∂T0).
    /// That coefficient is Σ c_q |A|^{2q} A, which gives the polar amplitude and phase equations exactly.
    /// </summary>
    internal static PerturbationMultipleScalesResult MultipleScales(PerturbationNonlinearity f)
    {
        if (f.TotalDegree > MaximumNonlinearDegree) return PerturbationMultipleScalesResult.Refuse("unsupported:nonlinearity-degree-outside-cap");
        var derivation = new List<string>
        {
            "ansatz: T0 = t, T1 = eps t, x = x_0(T0, T1) + eps x_1(T0, T1), x_0 = A(T1) e^{i T0} + conj",
            "order eps: x_1_T0T0 + x_1 = -2 x_0_T0T1 - f(x_0, x_0_T0); solvability: coefficient of e^{i T0} vanishes",
        };
        // Polynomials in A and conj(A): key (p, q) is A^p conj(A)^q, carrying the harmonic e^{i(p-q)T0}.
        var x0 = new Dictionary<(int, int), PerturbationGaussian> { [(1, 0)] = PerturbationGaussian.One, [(0, 1)] = PerturbationGaussian.One };
        var dx0 = new Dictionary<(int, int), PerturbationGaussian> { [(1, 0)] = ImaginaryOne, [(0, 1)] = -ImaginaryOne };
        var maxY = f.Terms.Count == 0 ? 0 : f.Terms.Max(t => t.PowerY);
        var maxDy = f.Terms.Count == 0 ? 0 : f.Terms.Max(t => t.PowerDy);
        var powersY = new List<Dictionary<(int, int), PerturbationGaussian>> { new() { [(0, 0)] = PerturbationGaussian.One } };
        for (var k = 1; k <= maxY; k++) powersY.Add(MultiplyMonomials(powersY[^1], x0));
        var powersDy = new List<Dictionary<(int, int), PerturbationGaussian>> { new() { [(0, 0)] = PerturbationGaussian.One } };
        for (var k = 1; k <= maxDy; k++) powersDy.Add(MultiplyMonomials(powersDy[^1], dx0));
        var total = new Dictionary<(int, int), PerturbationGaussian>();
        foreach (var (i, j, coefficient) in f.Terms)
            foreach (var (key, value) in MultiplyMonomials(powersY[i], powersDy[j]))
                total[key] = (total.TryGetValue(key, out var existing) ? existing : PerturbationGaussian.Zero) + value * coefficient;

        var degree = 0;
        var resonant = new List<PerturbationGaussian>();
        foreach (var ((p, q), value) in total)
            if (p - q == 1 && !value.IsZero) degree = Math.Max(degree, q);
        for (var q = 0; q <= degree; q++)
            resonant.Add(total.TryGetValue((q + 1, q), out var v) ? v : PerturbationGaussian.Zero);
        derivation.Add($"resonant coefficient of f: sum_q c_q |A|^(2q) A with {resonant.Count} term(s)");

        // A' = (i/2) h(|A|^2) A with h = sum c_q s^q, so a'/a = -Im h(a^2/4)/2 and phi' = Re h(a^2/4)/2.
        var four = new Rational(4, 1);
        var half = new Rational(1, 2);
        var rate = PerturbationFill.Rationals(2 * resonant.Count + 1);
        var phase = PerturbationFill.Rationals(2 * resonant.Count + 1);
        var drift = PerturbationFill.Rationals(resonant.Count);
        var scale = Rational.One;
        for (var q = 0; q < resonant.Count; q++)
        {
            drift[q] = -half * resonant[q].Im;
            rate[2 * q + 1] = drift[q] * scale;
            phase[2 * q] = half * resonant[q].Re * scale;
            scale = scale / four;
        }
        var amplitudeRate = new RPoly(rate);
        var phaseRate = new RPoly(phase);
        derivation.Add("amplitude equation a' = eps R(a) and phase equation phi' = eps Phi(a)");

        var driftInS = new RPoly(drift);
        if (driftInS.IsZero)
            return new(resonant, amplitudeRate, phaseRate, PerturbationAmplitudeBehavior.ConservativeFamily, [], AmpStatus.Formal, null, derivation);

        var bound = PerturbationRoots.CauchyBound(driftInS) + Rational.One;
        var isolated = PerturbationRoots.Isolate(driftInS, Rational.Zero, bound).Where(r => r.High > Rational.Zero).ToList();
        if (isolated.Count == 0)
        {
            // u has no positive root, so its sign on s > 0 is the sign at any positive point.
            var behavior = driftInS.Evaluate(Rational.One) < Rational.Zero ? PerturbationAmplitudeBehavior.DecaysToRest : PerturbationAmplitudeBehavior.GrowsWithoutBound;
            derivation.Add($"no positive balance amplitude: {behavior}");
            return new(resonant, amplitudeRate, phaseRate, behavior, [], AmpStatus.Formal, null, derivation);
        }

        var cycles = new List<PerturbationLimitCycle>();
        for (var index = 0; index < isolated.Count; index++)
        {
            var (low, high) = isolated[index];
            var leftBoundary = index == 0 ? Rational.Zero : isolated[index - 1].High;
            var rightBoundary = index == isolated.Count - 1 ? bound : isolated[index + 1].Low;
            var leftSample = (leftBoundary + low) / new Rational(2, 1);
            var rightSample = (high + rightBoundary) / new Rational(2, 1);
            var leftSign = driftInS.Evaluate(leftSample).CompareTo(Rational.Zero);
            var rightSign = driftInS.Evaluate(rightSample).CompareTo(Rational.Zero);
            var crosses = leftSign != rightSign;
            var stable = crosses && leftSign > 0 && rightSign < 0;
            // The sign pattern identifies the stability without needing the root to be rational.
            if (low != high)
            {
                var refined = PerturbationRoots.Refine(driftInS, (low, high), new Rational(1, 1_000_000_000_000));
                (low, high) = refined;
                // A root that is rational is recognised exactly: the simplest rational in the isolating interval is tested.
                var candidate = PerturbationRoots.SimplestRational(low, high);
                if (driftInS.Evaluate(candidate) == Rational.Zero) (low, high) = (candidate, candidate);
            }
            AConst? exact = null;
            Rational? shift = null;
            if (low == high)
            {
                exact = AConst.Of(four * low).Power(half);
                shift = half * Real(resonant, low);
            }
            var mid = (low + high) / new Rational(2, 1);
            var amplitude = 2 * Math.Sqrt(mid.ToDouble());
            cycles.Add(new(four * low, four * high, exact, amplitude, stable, !crosses, shift));
        }
        derivation.Add($"{cycles.Count} positive balance amplitude(s)");
        return new(resonant, amplitudeRate, phaseRate, PerturbationAmplitudeBehavior.LimitCycles, cycles, AmpStatus.Formal, null, derivation);
    }

    private static Rational Real(IReadOnlyList<PerturbationGaussian> coefficients, Rational s)
    {
        var total = Rational.Zero;
        var power = Rational.One;
        foreach (var c in coefficients)
        {
            total = total + c.Re * power;
            power = power * s;
        }
        return total;
    }

    private static Dictionary<(int, int), PerturbationGaussian> MultiplyMonomials(Dictionary<(int, int), PerturbationGaussian> a, Dictionary<(int, int), PerturbationGaussian> b)
    {
        var result = new Dictionary<(int, int), PerturbationGaussian>();
        foreach (var ((p1, q1), c1) in a)
            foreach (var ((p2, q2), c2) in b)
            {
                var key = (p1 + p2, q1 + q2);
                result[key] = (result.TryGetValue(key, out var existing) ? existing : PerturbationGaussian.Zero) + c1 * c2;
            }
        return result;
    }
}
