using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

internal enum PerturbationLayerSide { Left, Right }

/// <summary>One endpoint tested as a layer location: the inner-variable balance and whether its decaying solution exists.</summary>
internal sealed record PerturbationBalanceCandidate(PerturbationLayerSide Side, Rational Edge, Rational DecayRate, bool Decays, string Balance);

/// <summary>
/// The exact antiderivative of b/a split into a polynomial part, logarithmic or power terms at rational poles, and terms (B x + C)/(x^2 + P x + Q)
/// over monic quadratics irreducible over the rationals, which integrate to a logarithm plus an arctangent or a logarithm of a ratio.
/// </summary>
internal sealed class PerturbationOuterExponent
{
    internal PerturbationOuterExponent(
        RPoly polynomialPart,
        IReadOnlyList<(Rational Pole, Rational Coefficient, int Power)> terms,
        IReadOnlyList<(Rational P, Rational Q, Rational B, Rational C)> quadraticTerms,
        RFunc integrand)
    {
        PolynomialPart = polynomialPart;
        Terms = terms;
        QuadraticTerms = quadraticTerms;
        Integrand = integrand;
    }

    internal RPoly PolynomialPart { get; }
    internal IReadOnlyList<(Rational Pole, Rational Coefficient, int Power)> Terms { get; }

    /// <summary>Terms (B x + C)/(x^2 + P x + Q) with x^2 + P x + Q monic and irreducible over the rationals.</summary>
    internal IReadOnlyList<(Rational P, Rational Q, Rational B, Rational C)> QuadraticTerms { get; }

    /// <summary>The integrand b/a recombined from the parts; equal to b/a exactly, which is what makes the outer equation hold.</summary>
    internal RFunc Integrand { get; }

    /// <summary>Ψ(x) up to an additive constant, in double precision, for x away from the poles.</summary>
    internal double Evaluate(double x)
    {
        var total = 0.0;
        var anti = PolynomialPart.Antiderivative();
        for (var i = anti.Degree; i >= 0; i--) total = total * x + (double)anti[i].Numerator / (double)anti[i].Denominator;
        foreach (var (pole, coefficient, power) in Terms)
        {
            var d = x - pole.ToDouble();
            var c = coefficient.ToDouble();
            total += power == 1 ? c * Math.Log(Math.Abs(d)) : c * Math.Pow(d, 1 - power) / (1 - power);
        }
        foreach (var (pr, qr, br, cr) in QuadraticTerms)
        {
            double P = D(pr), Q = D(qr), B = D(br), C = D(cr);
            // (B x + C)/(x^2 + P x + Q) = (B/2)(2x + P)/(x^2 + P x + Q) + (C - B P/2)/((x + P/2)^2 + Q - P^2/4).
            var shift = x + P / 2;
            var rest = C - B * P / 2;
            total += B / 2 * Math.Log(Math.Abs(x * x + P * x + Q));
            var discriminant = Q - P * P / 4;
            if (discriminant > 0)
            {
                var root = Math.Sqrt(discriminant);
                total += rest / root * Math.Atan(shift / root);
            }
            else
            {
                // Real irrational roots: the quadratic is irreducible over the rationals but splits over the reals.
                var root = Math.Sqrt(-discriminant);
                total += rest / (2 * root) * Math.Log(Math.Abs((shift - root) / (shift + root)));
            }
        }
        return total;

        static double D(Rational r) => r.ToDouble();
    }
}

/// <summary>
/// The leading-order matched expansion of ε y″ + a(x) y′ + b(x) y = 0 on [L, R] with y(L) and y(R) given.
/// </summary>
internal sealed record PerturbationBoundaryLayerResult(
    PerturbationLayerSide Side,
    Rational Edge,
    Rational DecayRate,
    IReadOnlyList<PerturbationBalanceCandidate> Candidates,
    PerturbationOuterExponent? Exponent,
    double OuterAtEdge,
    double InnerConstant,
    double InnerAmplitude,
    PerturbationResidual? InnerResidual,
    PerturbationResidual? OuterResidual,
    AmpStatus Status,
    string? Refusal,
    IReadOnlyList<string> Derivation,
    Func<double, double>? OuterFunction,
    Func<double, double, double>? CompositeFunction)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static PerturbationBoundaryLayerResult Refuse(string reason, IReadOnlyList<PerturbationBalanceCandidate>? candidates = null, IReadOnlyList<string>? derivation = null) =>
        new(PerturbationLayerSide.Left, Rational.Zero, Rational.Zero, candidates ?? [], null, 0, 0, 0, null, null, AmpStatus.Formal, reason, derivation ?? [], null, null);

    internal double Outer(double x) => OuterFunction!(x);

    /// <summary>The uniformly valid composite at small parameter epsilon and position x.</summary>
    internal double Composite(double epsilon, double x) => CompositeFunction!(epsilon, x);
}

internal static class PerturbationBoundaryLayer
{
    /// <summary>Highest total degree allowed for the coefficient polynomials.</summary>
    internal const int MaximumCoefficientDegree = 12;

    /// <summary>
    /// Solves ε y″ + a(x) y′ + b(x) y = 0, y(left) = leftValue, y(right) = rightValue for small ε. The layer is placed by the dominant balance in the
    /// inner variable at each end: the inner equation is y_XX ± a(edge) y_X = 0 and a layer fits only where its solution decays into the interior.
    /// The sign of a must be constant on the interval, decided exactly; if a vanishes on the interval the balance is undecidable and the call is refused.
    /// The outer solution satisfies a y′ + b y = 0 with the condition at the other end, and the composite adds the inner correction fixed by matching.
    /// </summary>
    internal static PerturbationBoundaryLayerResult Solve(RPoly a, RPoly b, Rational left, Rational right, Rational leftValue, Rational rightValue)
    {
        if (!(left < right)) return PerturbationBoundaryLayerResult.Refuse("unsupported:empty-interval");
        if (a.IsZero) return PerturbationBoundaryLayerResult.Refuse("unsupported:undecidable-balance:first-derivative-coefficient-is-zero");
        if (a.Degree > MaximumCoefficientDegree || b.Degree > MaximumCoefficientDegree) return PerturbationBoundaryLayerResult.Refuse("unsupported:coefficient-degree-outside-cap");
        var derivation = new List<string> { "equation: eps y'' + a(x) y' + b(x) y = 0" };

        var aLeft = a.Evaluate(left);
        var aRight = a.Evaluate(right);
        var candidates = new List<PerturbationBalanceCandidate>
        {
            new(PerturbationLayerSide.Left, left, aLeft, aLeft > Rational.Zero, "inner variable X = (x - left)/eps gives y_XX + a(left) y_X = 0; decays into the interior only if a(left) > 0"),
            new(PerturbationLayerSide.Right, right, -aRight, aRight < Rational.Zero, "inner variable X = (right - x)/eps gives y_XX - a(right) y_X = 0; decays into the interior only if a(right) < 0"),
        };
        if (PerturbationRoots.CountDistinct(a, left, right) > 0)
        {
            derivation.Add("a(x) vanishes on the interval: the balance changes character inside it");
            return PerturbationBoundaryLayerResult.Refuse("unsupported:undecidable-balance:first-derivative-coefficient-vanishes-on-interval", candidates, derivation);
        }
        var viable = candidates.Where(c => c.Decays).ToList();
        if (viable.Count != 1)
            return PerturbationBoundaryLayerResult.Refuse("unsupported:undecidable-balance:no-unique-decaying-inner-solution", candidates, derivation);
        var layer = viable[0];
        derivation.Add($"dominant balance places the layer at the {layer.Side} end x = {layer.Edge}, decay rate {layer.DecayRate}, thickness eps/{layer.DecayRate}");

        if (!PartialFractionDecomposition.TryDecompose(b, a, out var quotient, out var parts, out var reason))
            return PerturbationBoundaryLayerResult.Refuse("unsupported:outer-integral:" + reason, candidates, derivation);
        var terms = new List<(Rational, Rational, int)>();
        var quadratics = new List<(Rational, Rational, Rational, Rational)>();
        var recombined = RFunc.FromPoly(quotient);
        foreach (var part in parts)
        {
            if (part.Factor.Degree == 2 && part.Power == 1 && part.Numerator.Degree <= 1)
            {
                // The poles are the roots of a, which do not lie on the interval (checked above), so the logarithms stay finite there.
                var lead = part.Factor[2];
                quadratics.Add((part.Factor[1] / lead, part.Factor[0] / lead, part.Numerator[1] / lead, part.Numerator[0] / lead));
                recombined += new RFunc(part.Numerator, part.Factor);
                continue;
            }
            if (part.Factor.Degree != 1 || part.Numerator.Degree > 0)
                return PerturbationBoundaryLayerResult.Refuse(
                    part.Factor.Degree == 2 ? "unsupported:outer-integral:repeated-irreducible-quadratic-factor" : "unsupported:outer-integral:irreducible-nonlinear-factor",
                    candidates, derivation);
            var pole = -part.Factor[0] / part.Factor[1];
            var coefficient = part.Numerator[0] / Power(part.Factor[1], part.Power);
            terms.Add((pole, coefficient, part.Power));
            recombined += new RFunc(RPoly.Const(coefficient), new RPoly([-pole, Rational.One]).Pow(part.Power));
        }
        var exact = new RFunc(b, a);
        if (!recombined.SameAs(exact))
            return PerturbationBoundaryLayerResult.Refuse("internal:outer-exponent-does-not-recombine", candidates, derivation);
        var exponent = new PerturbationOuterExponent(quotient, terms, quadratics, recombined);
        derivation.Add("outer solution y0 = C exp(-Psi(x)) with Psi' = b/a, recombined exactly from partial fractions");

        var edge = layer.Edge;
        var farEnd = layer.Side == PerturbationLayerSide.Left ? right : left;
        var farValue = layer.Side == PerturbationLayerSide.Left ? rightValue : leftValue;
        var edgeValue = layer.Side == PerturbationLayerSide.Left ? leftValue : rightValue;
        var farX = ToDouble(farEnd);
        var edgeX = ToDouble(edge);
        var psiFar = exponent.Evaluate(farX);
        var farConstant = ToDouble(farValue);
        double Outer(double x) => farConstant * Math.Exp(psiFar - exponent.Evaluate(x));
        var outerAtEdge = Outer(edgeX);
        var innerAmplitude = ToDouble(edgeValue) - outerAtEdge;
        derivation.Add("matching: the outer limit of the inner solution equals the inner limit of the outer solution, y0(edge)");
        derivation.Add("inner: y_i = y0(edge) + (boundary value - y0(edge)) exp(-rate X)");
        var side = layer.Side == PerturbationLayerSide.Left ? 1.0 : -1.0;
        var rate = ToDouble(layer.DecayRate);

        double Composite(double epsilon, double x) => Outer(x) + innerAmplitude * Math.Exp(-rate * side * (x - edgeX) / epsilon);

        var innerResidual = InnerResidual(a, b, edge, layer.Side, outerAtEdge, innerAmplitude);
        var outerResidual = OuterResidual(exact);
        return new(layer.Side, edge, layer.DecayRate, candidates, exponent, outerAtEdge, outerAtEdge, innerAmplitude, innerResidual, outerResidual, AmpStatus.Formal, null, derivation, Outer, Composite);
    }

    private static Rational Power(Rational r, int exponent)
    {
        var result = Rational.One;
        for (var i = 0; i < exponent; i++) result = result * r;
        return result;
    }

    private static double ToDouble(Rational r) => r.ToDouble();

    /// <summary>
    /// The outer residual is ε y0″, since y0 satisfies a y0′ + b y0 = 0 exactly. With Ψ′ = b/a, y0″ = y0 (Ψ′² − Ψ″), so the residual is of order ε exactly
    /// unless Ψ′² − Ψ″ vanishes identically.
    /// </summary>
    private static PerturbationResidual OuterResidual(RFunc psiPrime)
    {
        var curvature = psiPrime * psiPrime - psiPrime.Derivative();
        return curvature.IsZero ? new(1, null, true) : new(0, 1, true);
    }

    /// <summary>
    /// The inner residual in the inner variable X, as a series in ε with exact polynomial-in-X coefficients. With x = edge + sεX the equation is
    /// y_XX + s a(x) y_X + ε b(x) y = 0, and for y = C0 + C1 e^(−κX) the residual is C1 e^(−κX) W + ε b(x) C0 with W = a0 (a0 − a(x)) + ε b(x).
    /// The coefficients of ε^0 vanish identically; the first surviving order is reported.
    /// </summary>
    private static PerturbationResidual InnerResidual(RPoly a, RPoly b, Rational edge, PerturbationLayerSide side, double outerAtEdge, double amplitude)
    {
        var s = side == PerturbationLayerSide.Left ? Rational.One : -Rational.One;
        var order = a.Degree + b.Degree + 2;
        var aTaylor = Taylor(a, edge, order);
        var bTaylor = Taylor(b, edge, order);
        var a0 = aTaylor[0];
        // W_k(X) and the b-only term B_k(X) as polynomials in X, for k = 0..order.
        var vanishes = -1;
        int? leading = null;
        for (var k = 0; k <= order; k++)
        {
            var w = RPoly.Zero;
            var bk = RPoly.Zero;
            if (k >= 1)
            {
                w = w.Add(RPoly.X.Pow(k).Scale(-a0 * aTaylor[k] * Power(s, k)));
                var bTerm = RPoly.X.Pow(k - 1).Scale(bTaylor[k - 1] * Power(s, k - 1));
                w = w.Add(bTerm);
                bk = bTerm;
            }
            var active = (!w.IsZero && amplitude != 0.0) || (!bk.IsZero && outerAtEdge != 0.0);
            if (!active)
            {
                if (leading is null) vanishes = k;
                continue;
            }
            leading ??= k;
        }
        return new(vanishes, leading, true);
    }

    private static Rational[] Taylor(RPoly p, Rational at, int length)
    {
        var result = PerturbationFill.Rationals(length + 1);
        var current = p;
        var factorial = Rational.One;
        for (var k = 0; k <= length; k++)
        {
            result[k] = current.IsZero ? Rational.Zero : current.Evaluate(at) / factorial;
            current = current.Derivative();
            factorial = factorial * new Rational(k + 1, 1);
        }
        return result;
    }
}
