using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms;

/// <summary>
/// Fourier series of a polynomial on a symmetric interval, the Fourier transform and its inverse for a closed class of integrands, and the
/// unilateral Z-transform of sums of c n^k a^n. Each operation states its convention and refuses everything outside its class.
/// </summary>
public static class SeriesTransformOperations
{
    public const string FourierSeries = "fourier-series";
    public const string FourierTransform = "fourier-transform";
    public const string InverseFourierTransform = "inverse-fourier-transform";
    public const string ZTransform = "z-transform";
    public const string InverseZTransform = "inverse-z-transform";
    public const string BilateralZTransform = "bilateral-z-transform";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (FourierSeries, "Fourier coefficients a0, a_n, b_n of a polynomial on (-L, L), L rational or a rational multiple of pi, in closed form in n", (e, _) => EvaluateFourierSeries(e)),
        (FourierTransform, "Fourier transform F(w) = integral f(t) exp(-i w t) dt of sums of c t^k exp(-a t^2), c exp(-a |t|) and c/(t^2 + b), and of their products with cos or sin of a linear argument", (e, _) => EvaluateFourier(e, forward: true)),
        (InverseFourierTransform, "Inverse Fourier transform f(t) = (1/2 pi) integral F(w) exp(i w t) dw for the same integrand class", (e, _) => EvaluateFourier(e, forward: false)),
        (ZTransform, "Unilateral Z-transform X(z) = sum_{n>=0} x[n] z^-n of sums of c n^k a^n, with its region of convergence", (e, _) => EvaluateZ(e)),
        (InverseZTransform, "Inverse Z-transform of a rational X(z), including complex and irrational poles, for the region of convergence that contains the circle |z| = r (causal when r is omitted)", (e, _) => EvaluateInverseZ(e)),
        (BilateralZTransform, "Two-sided Z-transform bztransform(right, left, n, z): the n >= 0 part plus the n <= -1 part, each a sum of c n^k a^n, with the annulus of convergence (refused when it is empty)", (e, _) => EvaluateBilateralZ(e))
    ];

    internal static readonly string[] CallNames = ["fseries", "fourier", "invfourier", "ztransform", "invztransform", "bztransform"];

    private static bool TryCall(ExpressionNode e, string name, string operation, int count, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (e is FunctionExpression f && f.Name == name && f.Arguments.Length == count) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {count} arguments.", operation);
        return false;
    }

    private static ExpressionNode Const(Rational value, int piPower)
    {
        var coefficient = Ex.Rat(value);
        return piPower == 0 ? coefficient : Ex.Mul(coefficient, Ex.Pow(Ex.Pi, piPower));
    }

    // ---- Fourier series -------------------------------------------------------------------------------------------------------------

    // I_s(m) and I_c(m) over (-L, L) are sigma times sums of c L^j u^p with sigma = (-1)^n and u = 1/k, k = n pi / L.
    private sealed class Combination
    {
        public readonly Dictionary<(int LPower, int UPower), Rational> Terms = [];

        public void Add(int lPower, int uPower, Rational value)
        {
            if (value == Rational.Zero) return;
            var sum = (Terms.TryGetValue((lPower, uPower), out var existing) ? existing : Rational.Zero) + value;
            if (sum == Rational.Zero) Terms.Remove((lPower, uPower)); else Terms[(lPower, uPower)] = sum;
        }

        public Combination Scaled(Rational factor, int uShift = 0, int lShift = 0)
        {
            var result = new Combination();
            foreach (var ((l, u), v) in Terms) result.Add(l + lShift, u + uShift, v * factor);
            return result;
        }

        public void AddAll(Combination other)
        {
            foreach (var ((l, u), v) in other.Terms) Add(l, u, v);
        }
    }

    private static SymbolicResult EvaluateFourierSeries(ExpressionNode expression)
    {
        if (!TryCall(expression, "fseries", FourierSeries, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression x) return SymbolicResult.Failed("The second argument must be the variable name.", FourierSeries);
        if (!RPoly.TryParse(call.Arguments[0], x.Name, out var poly))
            return SymbolicResult.Failed("Only polynomials in the variable with rational coefficients are supported on the interval (-L, L). Nothing is guessed for other functions.", FourierSeries);
        Rational q;
        bool piHalfWidth;
        if (Ex.TryRational(call.Arguments[2], out var plain) && plain > Rational.Zero) { q = plain; piHalfWidth = false; }
        else if (SpecialValues.PiMultiple(call.Arguments[2]) is { } multiple && multiple > Rational.Zero) { q = multiple; piHalfWidth = true; }
        else return SymbolicResult.Failed("The half-width L must be a positive rational or a positive rational multiple of pi.", FourierSeries);

        // I_s(m), I_c(m) as combinations of L^j u^p (sigma is factored out).
        var maxDegree = poly.Degree;
        var cosine = new Combination[Math.Max(maxDegree, 0) + 1];
        var sine = new Combination[Math.Max(maxDegree, 0) + 1];
        cosine[0] = new Combination();
        sine[0] = new Combination();
        for (var m = 1; m <= maxDegree; m++)
        {
            var s = new Combination();
            s.Add(m, 1, m % 2 == 1 ? new Rational(-2, 1) : Rational.Zero);
            s.AddAll(cosine[m - 1].Scaled(new Rational(m, 1), uShift: 1));
            sine[m] = s;
            cosine[m] = sine[m - 1].Scaled(new Rational(-m, 1), uShift: 1);
        }

        var cosCoefficients = new Combination();
        var sinCoefficients = new Combination();
        for (var m = 0; m <= maxDegree; m++)
        {
            var c = poly[m];
            if (c == Rational.Zero) continue;
            cosCoefficients.AddAll(cosine[m].Scaled(c, lShift: -1));
            sinCoefficients.AddAll(sine[m].Scaled(c, lShift: -1));
        }

        var n = Ex.Sym("n");
        ExpressionNode Build(Combination combination)
        {
            if (combination.Terms.Count == 0) return Ex.Int(0);
            ExpressionNode? total = null;
            foreach (var ((l, u), v) in combination.Terms.OrderBy(t => t.Key.LPower).ThenBy(t => t.Key.UPower))
            {
                // L^l * u^p with u = L / (n pi): L = q pi gives q^(l+p) pi^l / n^p, L = q gives q^(l+p) / (pi^p n^p).
                var scalar = v * Ex.IntegerPower(q, l + u);
                var piPower = piHalfWidth ? l : -u;
                var piece = Const(scalar, piPower);
                if (u != 0) piece = Ex.Div(piece, Ex.Pow(n, u));
                total = total is null ? piece : Ex.Add(total, piece);
            }
            var sign = Ex.Pow(Ex.Int(-1), n);
            return Ex.Mul(sign, total!);
        }

        // a0 = (1/L) integral f = (2/L) sum_{m even} c_m L^(m+1)/(m+1), a polynomial in L.
        var a0Terms = new List<(int Power, Rational Value)>();
        for (var m = 0; m <= maxDegree; m += 2)
            if (poly[m] != Rational.Zero) a0Terms.Add((m, new Rational(2, 1) * poly[m] / new Rational(m + 1, 1)));
        ExpressionNode a0 = Ex.Int(0);
        foreach (var (power, value) in a0Terms)
        {
            var scalar = value * Ex.IntegerPower(q, power);
            var piece = Const(scalar, piHalfWidth ? power : 0);
            a0 = Ex.IsZero(a0) ? piece : Ex.Add(a0, piece);
        }

        var result = Ex.Fn("vector", a0, Build(cosCoefficients), Build(sinCoefficients));
        return SymbolicResult.Evaluated(result, FourierSeries) with { Rules = ["fourier-series-integration-by-parts"] };
    }

    // ---- Fourier transform ----------------------------------------------------------------------------------------------------------

    /// <summary>A real constant that is a rational multiple of a half-integer power of pi: C * pi^(Half/2).</summary>
    private readonly record struct PiScalar(Rational C, int Half)
    {
        public static PiScalar operator *(PiScalar a, PiScalar b) => new(a.C * b.C, a.Half + b.Half);

        public ExpressionNode ToExpression()
        {
            var whole = Math.DivRem(Half, 2, out var rem);
            if (rem < 0) { whole -= 1; rem += 2; }
            var core = whole == 0 ? Ex.Rat(C) : Ex.Mul(Ex.Rat(C), Ex.Pow(Ex.Pi, whole));
            return rem == 0 ? core : Ex.Mul(core, Ex.Fn("sqrt", Ex.Pi));
        }
    }

    private enum Kind { Gaussian, Exponential, Lorentzian, LorentzianOdd }

    /// <summary>
    /// One table term centred at Shift: its polynomial and parameter describe the function of (t - Shift). A modulated term is that function times
    /// e^(i Frequency t), further multiplied by i when Imaginary is set and by e^(i Phase).
    /// </summary>
    private sealed record Piece(Kind Kind, PiScalar Scalar, RPoly Polynomial, Rational Parameter)
    {
        public Rational Shift { get; init; } = Rational.Zero;
        public Rational Frequency { get; init; } = Rational.Zero;
        public bool Imaginary { get; init; }
        public Rational Phase { get; init; } = Rational.Zero;
    }

    /// <summary>One exponential of a product of cosines and sines: Scale · (i if Imaginary) · e^(i Phase) · e^(i Frequency t).</summary>
    private readonly record struct Mode(Rational Frequency, Rational Scale, bool Imaginary, Rational Phase)
    {
        public Mode Times(Mode other) => new(Frequency + other.Frequency, Imaginary && other.Imaginary ? Rational.Zero - Scale * other.Scale : Scale * other.Scale,
            Imaginary != other.Imaginary, Phase + other.Phase);
    }

    /// <summary>The most cosine and sine factors one product may carry; each doubles the number of pieces.</summary>
    private const int LargestModulation = 8;

    /// <summary>
    /// Splits a product, or the numerator of a quotient, into its factors cos(nu t + phi) and sin(nu t + phi) with rational nu and phi, or positive
    /// integer powers of them, and the rest. Each such factor is a sum of two exponentials, cos(u) = (e^(iu) + e^(-iu))/2 and
    /// sin(u) = (e^(iu) - e^(-iu))/(2i), so the product of them is a sum of modes. False when no factor is of that form.
    /// </summary>
    private static bool TrySplitModulation(ExpressionNode node, string t, out ExpressionNode rest, out List<Mode> modes)
    {
        rest = node;
        modes = [new Mode(Rational.Zero, Rational.One, false, Rational.Zero)];
        var (numerator, denominator) = node is BinaryExpression { Operator: "/" } q && Ex.Mentions(q.Left, t) ? (q.Left, q.Right) : (node, (ExpressionNode?)null);
        var others = new List<ExpressionNode>();
        var count = 0;
        foreach (var factor in Factors(numerator))
        {
            var (inner, power) = factor is BinaryExpression { Operator: "^" } w && Ex.TryRational(w.Right, out var e) && e.Denominator.IsOne && e > Rational.Zero && e.Numerator <= LargestModulation
                ? (w.Left, (int)e.Numerator) : (factor, 1);
            if (inner is not FunctionExpression { Name: "cos" or "sin", Arguments: [var argument] } trig || !RPoly.TryParse(argument, t, out var line) || line.Degree != 1)
            {
                others.Add(factor);
                continue;
            }
            count += power;
            if (count > LargestModulation) return false;
            var half = new Rational(1, 2);
            Mode[] pair = trig.Name == "cos"
                ? [new(line[1], half, false, line[0]), new(Rational.Zero - line[1], half, false, Rational.Zero - line[0])]
                : [new(line[1], Rational.Zero - half, true, line[0]), new(Rational.Zero - line[1], half, true, Rational.Zero - line[0])];
            for (var k = 0; k < power; k++) modes = [.. modes.SelectMany(m => pair.Select(m.Times))];
        }
        if (count == 0) return false;
        ExpressionNode remaining = others.Count == 0 ? Ex.Int(1) : others.Aggregate(Ex.Mul);
        rest = denominator is null ? remaining : Ex.Div(remaining, denominator);
        return true;
    }

    /// <summary>
    /// Multiplies out the first factor of a product (or of the numerator of a quotient) that is a sum mentioning t and is not a polynomial, so
    /// (2 + sin t) e^(-t^2) becomes 2 e^(-t^2) + sin t e^(-t^2). False when there is no such factor.
    /// </summary>
    private static bool TryDistribute(ExpressionNode node, string t, out ExpressionNode expanded)
    {
        expanded = node;
        var (numerator, denominator) = node is BinaryExpression { Operator: "/" } q && Ex.Mentions(q.Left, t) ? (q.Left, q.Right) : (node, (ExpressionNode?)null);
        var factors = Factors(numerator);
        if (factors.Count < 2 && denominator is null) return false;
        var index = factors.FindIndex(f => f is BinaryExpression { Operator: "+" or "-" } && Ex.Mentions(f, t) && !RPoly.TryParse(f, t, out _));
        if (index < 0) return false;
        var sum = (BinaryExpression)factors[index];
        ExpressionNode With(ExpressionNode part)
        {
            var product = factors.Select((f, k) => k == index ? part : f).Aggregate(Ex.Mul);
            return denominator is null ? product : Ex.Div(product, denominator);
        }
        expanded = sum.Operator == "+" ? Ex.Add(With(sum.Left), With(sum.Right)) : Ex.Sub(With(sum.Left), With(sum.Right));
        return true;
    }

    private static List<ExpressionNode> Factors(ExpressionNode node)
    {
        var factors = new List<ExpressionNode>();
        void Flatten(ExpressionNode n)
        {
            if (n is BinaryExpression { Operator: "*" } m) { Flatten(m.Left); Flatten(m.Right); }
            else factors.Add(n);
        }
        Flatten(node);
        return factors;
    }

    /// <summary>The polynomial p(u + c), so a polynomial in t becomes one in the shifted variable u = t - c.</summary>
    private static RPoly Recentre(RPoly p, Rational c)
    {
        var result = RPoly.Zero;
        var step = new RPoly([c, Rational.One]);
        for (var k = 0; k <= p.Degree; k++)
            if (p[k] != Rational.Zero) result = result.Add(step.Pow(k).Scale(p[k]));
        return result;
    }

    private static bool TryScalar(ExpressionNode node, out PiScalar scalar)
    {
        scalar = default;
        if (Ex.TryRational(node, out var r)) { scalar = new(r, 0); return true; }
        switch (node)
        {
            case NamedConstantExpression { Name: "pi" }: scalar = new(Rational.One, 2); return true;
            case FunctionExpression { Name: "sqrt", Arguments: [NamedConstantExpression { Name: "pi" }] }: scalar = new(Rational.One, 1); return true;
            case UnaryExpression { Operator: "-", Operand: var o } when TryScalar(o, out var inner): scalar = new(Rational.Zero - inner.C, inner.Half); return true;
            case BinaryExpression { Operator: "*" } p when TryScalar(p.Left, out var l) && TryScalar(p.Right, out var r2): scalar = l * r2; return true;
            case BinaryExpression { Operator: "/" } d when TryScalar(d.Left, out var l) && TryScalar(d.Right, out var den) && den.C != Rational.Zero:
                scalar = new(l.C / den.C, l.Half - den.Half); return true;
            case BinaryExpression { Operator: "^" } w when w.Left is NamedConstantExpression { Name: "pi" } && Ex.TryRational(w.Right, out var e) && e.Denominator <= 2:
                scalar = new(Rational.One, checked((int)(2 * e.Numerator / e.Denominator))); return true;
        }
        return false;
    }

    private static List<Piece>? Decompose(ExpressionNode node, string t)
    {
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Decompose(operand, t)?.Select(p => p with { Scalar = new(Rational.Zero - p.Scalar.C, p.Scalar.Half) }).ToList();
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return Decompose(operand, t);
            case BinaryExpression { Operator: "+" or "-" } sum:
                {
                    var l = Decompose(sum.Left, t);
                    var r = Decompose(sum.Right, t);
                    if (l is null || r is null) return null;
                    if (sum.Operator == "-") r = r.Select(p => p with { Scalar = new(Rational.Zero - p.Scalar.C, p.Scalar.Half) }).ToList();
                    l.AddRange(r);
                    return l;
                }
        }
        if (!Ex.Mentions(node, t)) return null; // a constant alone is a delta in frequency, outside this class
        // Modulation: multiplying by e^(i nu t) moves the transform by nu, so a cosine or sine factor turns each piece of the rest into two.
        if (TrySplitModulation(node, t, out var rest, out var modes))
        {
            var inner = Decompose(rest, t);
            if (inner is null) return null;
            var modulated = new List<Piece>();
            foreach (var mode in modes)
                foreach (var p in inner)
                {
                    var both = p.Imaginary && mode.Imaginary;
                    modulated.Add(p with
                    {
                        Scalar = new(both ? Rational.Zero - p.Scalar.C * mode.Scale : p.Scalar.C * mode.Scale, p.Scalar.Half),
                        Frequency = p.Frequency + mode.Frequency,
                        Imaginary = p.Imaginary != mode.Imaginary,
                        Phase = p.Phase + mode.Phase,
                    });
                }
            return modulated;
        }
        if (TryDistribute(node, t, out var expanded)) return Decompose(expanded, t);
        // Lorentzian: scalar / (t^2 + b).
        if (node is BinaryExpression { Operator: "/" } quotient)
        {
            if (!Ex.Mentions(quotient.Left, t) && TryScalar(quotient.Left, out var top) && RPoly.TryParse(quotient.Right, t, out var den)
                && den.Degree == 2 && (den[0] - den[1] * den[1] / (new Rational(4, 1) * den[2])) / den[2] > Rational.Zero)
            {
                var centre = Rational.Zero - den[1] / (new Rational(2, 1) * den[2]);
                var b = (den[0] - den[1] * den[1] / (new Rational(4, 1) * den[2])) / den[2];
                return [new Piece(Kind.Lorentzian, new(top.C / den[2], top.Half), RPoly.Zero, b) { Shift = centre }];
            }
            // (n1 t + n0) / (a t^2 + b1 t + b0) = n1 u/(a (u^2 + b)) + (n0 + n1 c)/(a (u^2 + b)) with u = t - c: an odd and an even Lorentzian.
            if (Ex.Mentions(quotient.Left, t) && RPoly.TryParse(quotient.Left, t, out var linear) && linear.Degree <= 1 && RPoly.TryParse(quotient.Right, t, out var den2)
                && den2.Degree == 2 && (den2[0] - den2[1] * den2[1] / (new Rational(4, 1) * den2[2])) / den2[2] > Rational.Zero)
            {
                var centre2 = Rational.Zero - den2[1] / (new Rational(2, 1) * den2[2]);
                var b2 = (den2[0] - den2[1] * den2[1] / (new Rational(4, 1) * den2[2])) / den2[2];
                var parts = new List<Piece>();
                var even = (linear[0] + linear[1] * centre2) / den2[2];
                var odd = linear[1] / den2[2];
                if (even != Rational.Zero) parts.Add(new Piece(Kind.Lorentzian, new(even, 0), RPoly.Zero, b2) { Shift = centre2 });
                if (odd != Rational.Zero) parts.Add(new Piece(Kind.LorentzianOdd, new(odd, 0), RPoly.Zero, b2) { Shift = centre2 });
                return parts;
            }
            if (!Ex.Mentions(quotient.Right, t) && TryScalar(quotient.Right, out var divisor) && divisor.C != Rational.Zero)
                return Decompose(quotient.Left, t)?.Select(p => p with { Scalar = new(p.Scalar.C / divisor.C, p.Scalar.Half - divisor.Half) }).ToList();
            return null;
        }
        // Product of a scalar, a polynomial and one exp factor.
        var factors = new List<ExpressionNode>();
        void Flatten(ExpressionNode n)
        {
            if (n is BinaryExpression { Operator: "*" } m) { Flatten(m.Left); Flatten(m.Right); }
            else factors.Add(n);
        }
        Flatten(node);
        var scalar = new PiScalar(Rational.One, 0);
        var polynomial = RPoly.One;
        ExpressionNode? exponent = null;
        foreach (var f in factors)
        {
            if (!Ex.Mentions(f, t))
            {
                if (!TryScalar(f, out var s)) return null;
                scalar *= s;
            }
            else if (f is FunctionExpression { Name: "exp", Arguments: [var arg] })
            {
                if (exponent is not null) return null;
                exponent = arg;
            }
            else if (f is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } power)
            {
                if (exponent is not null) return null;
                exponent = power.Right;
            }
            else if (RPoly.TryParse(f, t, out var p)) polynomial = polynomial.Mul(p);
            else if (f is UnaryExpression { Operator: "-", Operand: var neg } && RPoly.TryParse(neg, t, out var pn)) polynomial = polynomial.Mul(pn.Neg());
            else return null;
        }
        if (exponent is null) return null;
        if (RPoly.TryParse(exponent, t, out var q) && q.Degree == 2 && q[2] < Rational.Zero
            && q[0] - q[1] * q[1] / (new Rational(4, 1) * q[2]) == Rational.Zero)
        {
            var centre = Rational.Zero - q[1] / (new Rational(2, 1) * q[2]);
            return [new Piece(Kind.Gaussian, scalar, Recentre(polynomial, centre), Rational.Zero - q[2]) { Shift = centre }];
        }
        if (polynomial.Degree <= 8 && TryAbsExponent(exponent, t, out var slope, out var absCentre) && slope < Rational.Zero)
            return [new Piece(Kind.Exponential, scalar, Recentre(polynomial, absCentre), Rational.Zero - slope) { Shift = absCentre }];
        return null;
    }

    private static bool TryAbsExponent(ExpressionNode node, string t, out Rational coefficient, out Rational centre)
    {
        coefficient = Rational.Zero;
        centre = Rational.Zero;
        Rational scale = Rational.One, middle = Rational.Zero;
        bool IsAbs(ExpressionNode n)
        {
            if (n is not FunctionExpression { Name: "abs", Arguments: [var argument] } || !RPoly.TryParse(argument, t, out var line) || line.Degree != 1) return false;
            scale = line[1] < Rational.Zero ? Rational.Zero - line[1] : line[1];
            middle = Rational.Zero - line[0] / line[1];
            return true;
        }
        switch (node)
        {
            case var n when IsAbs(n): coefficient = scale; centre = middle; return true;
            case UnaryExpression { Operator: "-", Operand: var o } when TryAbsExponent(o, t, out var inner, out var innerCentre): coefficient = Rational.Zero - inner; centre = innerCentre; return true;
            case BinaryExpression { Operator: "*" } p when Ex.TryRational(p.Left, out var l) && IsAbs(p.Right): coefficient = l * scale; centre = middle; return true;
            case BinaryExpression { Operator: "*" } p when Ex.TryRational(p.Right, out var r) && IsAbs(p.Left): coefficient = r * scale; centre = middle; return true;
        }
        return false;
    }

    private static SymbolicResult EvaluateFourier(ExpressionNode expression, bool forward)
    {
        var (name, operation) = forward ? ("fourier", FourierTransform) : ("invfourier", InverseFourierTransform);
        if (!TryCall(expression, name, operation, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression from || call.Arguments[2] is not SymbolExpression to || from.Name == to.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct names (the integration variable, then the transform variable).", operation);
        var pieces = Decompose(call.Arguments[0], from.Name);
        if (pieces is null || pieces.Count == 0)
            return SymbolicResult.Failed("Only sums of c t^k exp(-a t^2), c exp(-a |t|) and (n1 t + n0)/(t^2 + b) with a rational b > 0, and their products with cos or sin of a rational linear argument, are supported. Nothing is guessed for other forms.", operation);

        // Kernel exp(-i w t) forward, exp(+i w t) inverse; the inverse also carries the factor 1/(2 pi).
        var variable = Ex.Sym(to.Name);
        ExpressionNode? total = null;
        foreach (var piece in pieces)
        {
            var scalar = forward ? piece.Scalar : new PiScalar(piece.Scalar.C / new Rational(2, 1), piece.Scalar.Half - 2);
            ExpressionNode term;
            switch (piece.Kind)
            {
                case Kind.Gaussian:
                    {
                        // integral t^k exp(-a t^2) exp(-i s w t) dt = (i s d/dw)^k [ sqrt(pi/a) exp(-w^2/(4a)) ].
                        var a = piece.Parameter;
                        var beta = Rational.One / (new Rational(4, 1) * a);
                        var derivative = RPoly.One;
                        ExpressionNode? sum = null;
                        var derivatives = new List<RPoly> { RPoly.One };
                        for (var k = 1; k <= piece.Polynomial.Degree; k++)
                        {
                            derivative = derivative.Derivative().Sub(new RPoly([Rational.Zero, new Rational(2, 1) * beta]).Mul(derivative));
                            derivatives.Add(derivative);
                        }
                        var radicalRoot = ExactRationalRoot(Rational.One / a);
                        var radical = radicalRoot is { } root ? (ExpressionNode)Ex.Rat(root) : Ex.Fn("sqrt", Ex.Rat(Rational.One / a));
                        for (var k = 0; k <= piece.Polynomial.Degree; k++)
                        {
                            var c = piece.Polynomial[k];
                            if (c == Rational.Zero) continue;
                            // (i s)^k with s = +1 forward and -1 inverse: i^k (-1)^k for the inverse.
                            var sign = !forward && k % 2 == 1 ? -c : c;
                            var imag = (k % 4) switch { 0 => (Rational.One, 0), 1 => (Rational.One, 1), 2 => (-Rational.One, 0), _ => (-Rational.One, 1) };
                            ExpressionNode part = Ex.Mul(Ex.Rat(sign * imag.Item1), derivatives[k].ToExpression(to.Name));
                            if (imag.Item2 == 1) part = Ex.Mul(part, Ex.Sym("i"));
                            sum = sum is null ? part : Ex.Add(sum, part);
                        }
                        var half = new PiScalar(scalar.C, scalar.Half + 1);
                        var gaussian = Ex.Fn("exp", Ex.Mul(Ex.Rat(Rational.Zero - beta), Ex.Pow(variable, 2)));
                        term = Ex.Mul(Ex.Mul(half.ToExpression(), radical), Ex.Mul(sum!, gaussian));
                        break;
                    }
                case Kind.Exponential:
                    {
                        // integral exp(-a|t|) exp(-i w t) dt = 2a / (a^2 + w^2), real and even so it is the same for both kernels.
                        var a = piece.Parameter;
                        // t^k times it gives i^k (or (-i)^k for the inverse kernel) times the k-th derivative in w, kept as N_k / (a^2 + w^2)^(k+1).
                        var denominator = new RPoly([a * a, Rational.Zero, Rational.One]);
                        var numeratorPoly = RPoly.Const(new Rational(2, 1) * a);
                        ExpressionNode? sum = null;
                        for (var k = 0; k <= piece.Polynomial.Degree; k++)
                        {
                            if (k > 0) numeratorPoly = numeratorPoly.Derivative().Mul(denominator).Sub(numeratorPoly.Mul(denominator.Derivative()).Scale(new Rational(k, 1)));
                            var c = piece.Polynomial[k];
                            if (c == Rational.Zero) continue;
                            var signed = !forward && k % 2 == 1 ? -c : c;
                            var imag = (k % 4) switch { 0 => (Rational.One, 0), 1 => (Rational.One, 1), 2 => (-Rational.One, 0), _ => (-Rational.One, 1) };
                            ExpressionNode part = Ex.Mul(Ex.Rat(signed * imag.Item1), Ex.Div(numeratorPoly.ToExpression(to.Name), Ex.Pow(Ex.Add(Ex.Rat(a * a), Ex.Pow(variable, 2)), k + 1)));
                            if (imag.Item2 == 1) part = Ex.Mul(part, Ex.Sym("i"));
                            sum = sum is null ? part : Ex.Add(sum, part);
                        }
                        term = sum is null ? Ex.Int(0) : Ex.Mul(scalar.ToExpression(), sum);
                        break;
                    }
                case Kind.LorentzianOdd:
                    {
                        // integral t/(t^2 + b) exp(-i w t) dt = -i pi sgn(w) exp(-sqrt(b) |w|); the inverse kernel flips the sign of i.
                        var b = piece.Parameter;
                        var root = ExactRationalRoot(b);
                        var rootExpression = root is { } r ? (ExpressionNode)Ex.Rat(r) : Ex.Fn("sqrt", Ex.Rat(b));
                        var amplitude = new PiScalar(scalar.C, scalar.Half + 2).ToExpression();
                        var imaginary = forward ? Ex.Neg(Ex.Sym("i")) : Ex.Sym("i");
                        term = Ex.Mul(Ex.Mul(Ex.Mul(amplitude, imaginary), Ex.Fn("sign", variable)), Ex.Fn("exp", Ex.Neg(Ex.Mul(rootExpression, Ex.Fn("abs", variable)))));
                        break;
                    }
                default:
                    {
                        // integral 1/(t^2 + b) exp(-i w t) dt = (pi / sqrt(b)) exp(-sqrt(b) |w|).
                        var b = piece.Parameter;
                        var root = ExactRationalRoot(b);
                        var rootExpression = root is { } r ? (ExpressionNode)Ex.Rat(r) : Ex.Fn("sqrt", Ex.Rat(b));
                        var amplitude = Ex.Div(new PiScalar(scalar.C, scalar.Half + 2).ToExpression(), rootExpression);
                        term = Ex.Mul(amplitude, Ex.Fn("exp", Ex.Neg(Ex.Mul(rootExpression, Ex.Fn("abs", variable)))));
                        break;
                    }
            }
            if (piece.Shift != Rational.Zero)
                term = Ex.Mul(term, Ex.Fn("exp", Ex.Mul(Ex.Mul(Ex.Rat(forward ? Rational.Zero - piece.Shift : piece.Shift), Ex.Sym("i")), variable)));
            // With the kernel exp(-i s w t), s = +1 forward and -1 inverse, g(t) e^(i nu t) has the transform G(w - s nu): the whole term of g,
            // its shift factor included, is moved.
            if (piece.Frequency != Rational.Zero)
                term = Ex.Substitute(term, to.Name, Ex.Add(variable, Ex.Rat(forward ? Rational.Zero - piece.Frequency : piece.Frequency)));
            if (piece.Imaginary) term = Ex.Mul(Ex.Sym("i"), term);
            if (piece.Phase != Rational.Zero) term = Ex.Mul(term, Ex.Fn("exp", Ex.Mul(Ex.Rat(piece.Phase), Ex.Sym("i"))));
            total = total is null ? term : Ex.Add(total, term);
        }
        return SymbolicResult.Evaluated(total!, operation) with { Rules = [forward ? "fourier-transform-table" : "inverse-fourier-transform-table"] };
    }

    private static Rational? ExactRationalRoot(Rational value)
    {
        if (value <= Rational.Zero) return null;
        var num = Isqrt(value.Numerator);
        var den = Isqrt(value.Denominator);
        return num is null || den is null ? null : new Rational(num.Value, den.Value);
    }

    private static BigInteger? Isqrt(BigInteger value)
    {
        if (value.Sign <= 0) return null;
        var x = (BigInteger)Math.Sqrt((double)value);
        for (var i = 0; i < 4 && !x.IsZero; i++) x = (x + value / x) / 2;
        for (var c = x - 2; c <= x + 2; c++)
            if (c.Sign > 0 && c * c == value) return c;
        return null;
    }

    // ---- Z-transform ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateZ(ExpressionNode expression)
    {
        if (!TryCall(expression, "ztransform", ZTransform, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression n || call.Arguments[2] is not SymbolExpression z || n.Name == z.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct names (the index, then the transform variable).", ZTransform);
        var terms = new List<(ExpressionNode Coefficient, int Power, ExpressionNode Base)>();
        if (!DecomposeSequence(call.Arguments[0], n.Name, z.Name, Ex.Int(1), terms))
            return SymbolicResult.Failed("Only sums of c n^k a^n with a natural number k and a base a free of n and z (and not 0) are supported. Nothing is guessed for other sequences.", ZTransform);
        if (terms.Count == 0) return SymbolicResult.Evaluated(Ex.Int(0), ZTransform);

        var zNode = Ex.Sym(z.Name);
        var bases = new List<ExpressionNode>();
        var total = CausalZ(terms, zNode, bases);
        var conditions = bases.Select(b => (ExpressionNode)new BinaryExpression(">", Ex.Fn("abs", zNode), Ex.Fn("abs", b))).ToList();
        return SymbolicResult.Conditional(total!, new Dictionary<string, string>(), ZTransform, conditions) with { Rules = ["z-transform-geometric-stirling"] };
    }

    /// <summary>sum_{n>=0} of the terms c n^k a^n z^-n in closed form; the nonzero bases are returned so the caller can state |z| > |a|.</summary>
    private static ExpressionNode? CausalZ(List<(ExpressionNode Coefficient, int Power, ExpressionNode Base)> terms, ExpressionNode zNode, List<ExpressionNode> bases)
    {
        ExpressionNode? total = null;
        var seenBases = new HashSet<string>();
        foreach (var (coefficient, power, @base) in terms)
        {
            // sum n^k x^n = sum_j S(k,j) j! x^j/(1-x)^(j+1) with x = a/z, so Z{n^k a^n} = sum_j S(k,j) j! a^j z/(z-a)^(j+1).
            if (Ex.IsZero(@base))
            {
                total = total is null ? coefficient : Ex.Add(total, coefficient);
                continue;
            }
            ExpressionNode? piece = null;
            var stirling = StirlingSecond(power);
            var factorial = BigInteger.One;
            for (var j = 0; j <= power; j++)
            {
                if (j > 0) factorial *= j;
                var s = stirling[j];
                if (s.IsZero) continue;
                var weight = Ex.Int((long)(s * factorial));
                var numerator = Ex.Mul(Ex.Mul(weight, j == 0 ? Ex.Int(1) : Ex.Pow(@base, j)), zNode);
                var denominator = Ex.Pow(Ex.Sub(zNode, @base), j + 1);
                var part = Ex.Div(numerator, denominator);
                piece = piece is null ? part : Ex.Add(piece, part);
            }
            var scaled = Ex.IsOne(coefficient) ? piece! : Ex.Mul(coefficient, piece!);
            total = total is null ? scaled : Ex.Add(total, scaled);
            if (seenBases.Add(@base.CanonicalForm)) bases.Add(@base);
        }
        return total;
    }

    /// <summary>sum_{n&lt;=-1} of the terms c n^k a^n z^-n. With x = z/a this is (-1)^k sum_{m>=1} m^k x^m, so Z{n^k a^n u[-n-1]} = (-1)^k sum_j S(k,j) j! a z^j/(a-z)^(j+1), and z/(a-z) for k = 0.</summary>
    private static ExpressionNode? AnticausalZ(List<(ExpressionNode Coefficient, int Power, ExpressionNode Base)> terms, ExpressionNode zNode, List<ExpressionNode> bases)
    {
        ExpressionNode? total = null;
        var seenBases = new HashSet<string>();
        foreach (var (coefficient, power, @base) in terms)
        {
            // 0^n for n <= -1 is undefined, so a zero base has no anticausal transform.
            if (Ex.IsZero(@base)) return null;
            ExpressionNode piece;
            if (power == 0) piece = Ex.Div(zNode, Ex.Sub(@base, zNode));
            else
            {
                ExpressionNode? sum = null;
                var stirling = StirlingSecond(power);
                var factorial = BigInteger.One;
                for (var j = 0; j <= power; j++)
                {
                    if (j > 0) factorial *= j;
                    var s = stirling[j];
                    if (s.IsZero) continue;
                    var part = Ex.Div(Ex.Mul(Ex.Mul(Ex.Int((long)(s * factorial)), @base), j == 0 ? Ex.Int(1) : Ex.Pow(zNode, j)), Ex.Pow(Ex.Sub(@base, zNode), j + 1));
                    sum = sum is null ? part : Ex.Add(sum, part);
                }
                piece = power % 2 == 0 ? sum! : Ex.Neg(sum!);
            }
            var scaled = Ex.IsOne(coefficient) ? piece : Ex.Mul(coefficient, piece);
            total = total is null ? scaled : Ex.Add(total, scaled);
            if (seenBases.Add(@base.CanonicalForm)) bases.Add(@base);
        }
        return total;
    }

    private static bool TryMagnitude(ExpressionNode node, out double magnitude)
    {
        magnitude = double.NaN;
        if (!DoubleFunction.TryCompile(node, "\u0001", out var f, out _)) return false;
        try { magnitude = Math.Abs(f(0)); } catch (Exception) { return false; }
        return double.IsFinite(magnitude);
    }

    /// <summary>
    /// The two-sided Z-transform of a sequence given as a right-sided part (n >= 0) and a left-sided part (n &lt;= -1), each a sum of c n^k a^n:
    /// X(z) = sum_{n>=0} + sum_{n&lt;=-1}. It exists only where |z| > every right base and |z| &lt; every left base, so an empty annulus is refused.
    /// </summary>
    private static SymbolicResult EvaluateBilateralZ(ExpressionNode expression)
    {
        if (!TryCall(expression, "bztransform", BilateralZTransform, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[2] is not SymbolExpression n || call.Arguments[3] is not SymbolExpression z || n.Name == z.Name)
            return SymbolicResult.Failed("The third and fourth arguments must be two distinct names (the index, then the transform variable).", BilateralZTransform);
        var right = new List<(ExpressionNode Coefficient, int Power, ExpressionNode Base)>();
        var left = new List<(ExpressionNode Coefficient, int Power, ExpressionNode Base)>();
        if (!DecomposeSequence(call.Arguments[0], n.Name, z.Name, Ex.Int(1), right) || !DecomposeSequence(call.Arguments[1], n.Name, z.Name, Ex.Int(1), left))
            return SymbolicResult.Failed("Each part must be a sum of c n^k a^n with a natural number k and a base a free of n and z (and not 0). Nothing is guessed for other sequences.", BilateralZTransform);
        var zNode = Ex.Sym(z.Name);
        var rightBases = new List<ExpressionNode>();
        var leftBases = new List<ExpressionNode>();
        var rightTotal = CausalZ(right, zNode, rightBases);
        var leftTotal = AnticausalZ(left, zNode, leftBases);
        if (left.Count > 0 && leftTotal is null)
            return SymbolicResult.Failed("The left-sided part contains 0^n, which is undefined for negative n.", BilateralZTransform);
        if (rightTotal is null && leftTotal is null) return SymbolicResult.Evaluated(Ex.Int(0), BilateralZTransform);
        double outer = 0, inner = double.PositiveInfinity;
        var numeric = true;
        foreach (var b in rightBases) if (TryMagnitude(b, out var m)) outer = Math.Max(outer, m); else numeric = false;
        foreach (var b in leftBases) if (TryMagnitude(b, out var m)) inner = Math.Min(inner, m); else numeric = false;
        if (numeric && rightBases.Count > 0 && leftBases.Count > 0 && outer >= inner)
            return SymbolicResult.Failed("The right-sided part needs |z| greater than " + outer.ToString("R", System.Globalization.CultureInfo.InvariantCulture) + " and the left-sided part needs |z| less than " + inner.ToString("R", System.Globalization.CultureInfo.InvariantCulture) + ", so there is no annulus where both sums converge and the two-sided transform does not exist.", BilateralZTransform);
        var total = rightTotal is null ? leftTotal! : leftTotal is null ? rightTotal : Ex.Add(rightTotal, leftTotal);
        var conditions = new List<ExpressionNode>();
        foreach (var b in rightBases) conditions.Add(new BinaryExpression(">", Ex.Fn("abs", zNode), Ex.Fn("abs", b)));
        foreach (var b in leftBases) conditions.Add(new BinaryExpression("<", Ex.Fn("abs", zNode), Ex.Fn("abs", b)));
        var rules = new List<string> { "bilateral-z-transform-geometric-stirling", rightBases.Count > 0 && leftBases.Count > 0 ? "annular-region-of-convergence" : leftBases.Count > 0 ? "anticausal-region-of-convergence" : "causal-region-of-convergence" };
        return SymbolicResult.Conditional(total, new Dictionary<string, string>(), BilateralZTransform, conditions) with { Rules = rules };
    }

    /// <summary>
    /// x[n] from a rational X(z) with rational real poles. X(z)/z is split into partial fractions: A/(z-p)^m inverts to A C(n,m-1) p^(n-m+1) for n >= 0 when |p| &lt; r (the region of convergence lies outside the pole)
    /// and to the negative of that for n &lt;= -1 when |p| &gt; r; a pole at 0 and the polynomial part give single samples. A pole on the circle |z| = r is refused because a region of convergence cannot contain a pole.
    /// </summary>
    private static SymbolicResult EvaluateInverseZ(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "invztransform", Arguments.Length: 3 or 4 } call)
            return SymbolicResult.Failed("The inverse-z-transform operation expects invztransform(X, z, n) or invztransform(X, z, n, r).", InverseZTransform);
        if (call.Arguments[1] is not SymbolExpression z || call.Arguments[2] is not SymbolExpression n || n.Name == z.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct names (the transform variable, then the index).", InverseZTransform);
        Rational? radius = null;
        if (call.Arguments.Length == 4)
        {
            if (!Ex.TryRational(call.Arguments[3], out var r) || r <= Rational.Zero)
                return SymbolicResult.Failed("The radius r that selects the region of convergence must be a positive rational.", InverseZTransform);
            radius = r;
        }
        if (!RationalFunction.TryParse(call.Arguments[0], z.Name, out var function))
            return SymbolicResult.Failed("X(z) must be a rational function of the variable with rational coefficients.", InverseZTransform);
        var denominator = function.Denominator.Mul(RPoly.X);
        if (!Calculus.PartialFractionDecomposition.TryDecompose(function.Numerator, denominator, out var quotient, out var terms, out var reason, keepUnfactored: true))
            return SymbolicResult.Failed("No exact partial fractions: " + reason, InverseZTransform);
        var numericCausal = new List<HighDegreeZPoles.Pole>();
        var numericAnti = new List<HighDegreeZPoles.Pole>();
        foreach (var term in terms.Where(t => t.Factor.Degree > 2))
        {
            if (!HighDegreeZPoles.TryBuild(term, out var high, out var highReason))
                return SymbolicResult.Failed(highReason, InverseZTransform);
            foreach (var pole in high.Poles)
            {
                var size = pole.Root.Magnitude;
                if (radius is { } circle)
                {
                    var r = circle.ToDouble();
                    if (Math.Abs(size - r) <= 1e-9 * Math.Max(1, r))
                        return SymbolicResult.Failed("A pole lies on the circle |z| = r, and a region of convergence cannot contain a pole.", InverseZTransform);
                    (size < r ? numericCausal : numericAnti).Add(pole);
                }
                else numericCausal.Add(pole);
            }
        }
        if (!quotient.IsZero && radius is null)
            return SymbolicResult.Failed("X(z) grows like a power of z at infinity, so no causal sequence has this transform; give a finite radius r for a two-sided region of convergence.", InverseZTransform);

        var deltas = new SortedDictionary<int, Rational>();
        void Delta(int index, Rational value) => deltas[index] = deltas.GetValueOrDefault(index, Rational.Zero) + value;
        for (var k = 0; k <= quotient.Degree; k++)
            if (quotient[k] != Rational.Zero) Delta(-(k + 1), quotient[k]);          // q_k z^(k+1)  <->  delta[n + k + 1]

        var nNode = Ex.Sym(n.Name);
        ExpressionNode? causal = null, anti = null;
        var causalTerms = new List<(Rational Coefficient, Rational Pole, int Order)>();
        var antiTerms = new List<(Rational Coefficient, Rational Pole, int Order)>();
        Rational? largestCausal = null, smallestAnti = null;
        var groups = new List<QuadraticZGroup>();
        foreach (var set in terms.Where(t => t.Factor.Degree == 2).GroupBy(t => string.Join(",", t.Factor.Coefficients)))
        {
            if (!QuadraticZGroup.TryBuild(set.First().Factor, set.Select(t => (t.Numerator, t.Power)).ToList(), out var group, out var groupReason))
                return SymbolicResult.Failed(groupReason, InverseZTransform);
            var refusal = group.Resolve(radius, Ex.Sym(n.Name), Ex.Sym(z.Name));
            if (refusal is not null) return SymbolicResult.Failed(refusal, InverseZTransform);
            groups.Add(group);
        }
        foreach (var term in terms.Where(t => t.Factor.Degree == 1))
        {
            var pole = -term.Factor[0];
            var a = term.Numerator[0];
            if (pole == Rational.Zero) { Delta(term.Power - 1, a); continue; }           // A / z^m inside X/z  <->  A z^(1-m)
            var magnitude = pole < Rational.Zero ? -pole : pole;
            if (radius is { } r && magnitude == r)
                return SymbolicResult.Failed("A pole lies on the circle |z| = r, and a region of convergence cannot contain a pole.", InverseZTransform);
            var coefficient = a / RationalPower(pole, term.Power - 1);
            if (radius is null || magnitude < radius.Value)
            {
                causalTerms.Add((coefficient, pole, term.Power - 1));
                largestCausal = largestCausal is { } lc && lc >= magnitude ? lc : magnitude;
            }
            else
            {
                antiTerms.Add((-coefficient, pole, term.Power - 1));
                smallestAnti = smallestAnti is { } sa && sa <= magnitude ? sa : magnitude;
            }
        }

        ExpressionNode Binomial(int order)
        {
            ExpressionNode product = Ex.Int(1);
            var factorial = BigInteger.One;
            for (var i = 0; i < order; i++) { product = Ex.Mul(product, i == 0 ? nNode : Ex.Sub(nNode, Ex.Int(i))); factorial *= i + 1; }
            return order == 0 ? product : Ex.Div(product, Ex.Rat(new Rational(factorial, 1)));
        }
        ExpressionNode Sum(List<(Rational Coefficient, Rational Pole, int Order)> parts)
        {
            ExpressionNode? total = null;
            foreach (var (coefficient, pole, order) in parts)
            {
                var piece = Ex.Mul(Ex.Rat(coefficient), Ex.Pow(Ex.Rat(pole), nNode));
                if (order > 0) piece = Ex.Mul(piece, Binomial(order));
                total = total is null ? piece : Ex.Add(total, piece);
            }
            return total!;
        }
        Rational Value(List<(Rational Coefficient, Rational Pole, int Order)> parts, int index)
        {
            var total = Rational.Zero;
            foreach (var (coefficient, pole, order) in parts)
            {
                var binomial = Rational.One;
                for (var i = 0; i < order; i++) binomial = binomial * new Rational(index - i, i + 1);
                total += coefficient * binomial * RationalPower(pole, index);
            }
            return total;
        }
        if (causalTerms.Count > 0) causal = Sum(causalTerms);
        if (antiTerms.Count > 0) anti = Sum(antiTerms);
        if (HighDegreeZPoles.Form(numericCausal, nNode, false) is { } numericCausalForm) causal = causal is null ? numericCausalForm : Ex.Add(causal, numericCausalForm);
        if (HighDegreeZPoles.Form(numericAnti, nNode, true) is { } numericAntiForm) anti = anti is null ? numericAntiForm : Ex.Add(anti, numericAntiForm);
        foreach (var g in groups)
        {
            if (g.Causal is not null) causal = causal is null ? g.Causal : Ex.Add(causal, g.Causal);
            if (g.Anti is not null) anti = anti is null ? g.Anti : Ex.Add(anti, g.Anti);
        }

        var branches = new List<PiecewiseExpression.Branch>();
        foreach (var (index, delta) in deltas)
        {
            var formula = index >= 0 ? Value(causalTerms, index) : Value(antiTerms, index);
            var numericAt = index >= 0 ? HighDegreeZPoles.ValueAt(numericCausal, index, false) : HighDegreeZPoles.ValueAt(numericAnti, index, true);
            if (delta == Rational.Zero) continue;
            var total = formula + delta;
            ExpressionNode? radicals = null;
            foreach (var g in groups)
            {
                var (gu, gv) = g.ValueAt(index);
                total += gu;
                if (gv != Rational.Zero) radicals = radicals is null ? Ex.Mul(Ex.Rat(gv), Ex.Fn("sqrt", Ex.Rat(g.Discriminant))) : Ex.Add(radicals, Ex.Mul(Ex.Rat(gv), Ex.Fn("sqrt", Ex.Rat(g.Discriminant))));
            }
            ExpressionNode at = radicals is null ? Ex.Rat(total) : Ex.Add(Ex.Rat(total), radicals);
            if (numericAt != 0 && double.IsFinite(numericAt)) at = Ex.Add(at, Ex.Literal(numericAt));
            branches.Add(new(new BinaryExpression("==", nNode, Ex.Int(index)), at));
        }
        if (causal is not null) branches.Add(new(new BinaryExpression(">=", nNode, Ex.Int(0)), causal));
        if (anti is not null) branches.Add(new(new BinaryExpression("<=", nNode, Ex.Int(-1)), anti));
        if (branches.Count == 0) return SymbolicResult.Evaluated(Ex.Int(0), InverseZTransform);
        ExpressionNode value = branches.Count == 1 && causal is not null && deltas.Count == 0 && anti is null ? causal : new PiecewiseExpression(branches, Ex.Int(0));
        var zNode = Ex.Sym(z.Name);
        var conditions = new List<ExpressionNode>();
        if (largestCausal is { } outer) conditions.Add(new BinaryExpression(">", Ex.Fn("abs", zNode), Ex.Rat(outer)));
        if (smallestAnti is { } inner) conditions.Add(new BinaryExpression("<", Ex.Fn("abs", zNode), Ex.Rat(inner)));
        if (numericCausal.Count > 0) conditions.Add(new BinaryExpression(">", Ex.Fn("abs", zNode), Ex.Literal(numericCausal.Max(p => p.Root.Magnitude))));
        if (numericAnti.Count > 0) conditions.Add(new BinaryExpression("<", Ex.Fn("abs", zNode), Ex.Literal(numericAnti.Min(p => p.Root.Magnitude))));
        foreach (var g in groups) { conditions.AddRange(g.CausalConditions); conditions.AddRange(g.AntiConditions); }
        var rules = new List<string> { "inverse-z-partial-fractions-of-x-over-z", causal is not null && anti is not null ? "annular-region-of-convergence" : anti is not null ? "anticausal-region-of-convergence" : "causal-region-of-convergence" };
        if (numericCausal.Count + numericAnti.Count > 0) rules.Add("numerical-roots-of-irreducible-factor");
        return conditions.Count == 0
            ? SymbolicResult.Evaluated(value, InverseZTransform) with { Rules = rules }
            : SymbolicResult.Conditional(value, new Dictionary<string, string>(), InverseZTransform, conditions) with { Rules = rules };
    }

    private static Rational RationalPower(Rational value, int exponent)
    {
        var result = Rational.One;
        for (var i = 0; i < Math.Abs(exponent); i++) result *= value;
        return exponent < 0 ? Rational.One / result : result;
    }

    private static BigInteger[] StirlingSecond(int k)
    {
        var row = new BigInteger[k + 1];
        row[0] = BigInteger.One;
        for (var i = 1; i <= k; i++)
        {
            var next = new BigInteger[k + 1];
            for (var j = 1; j <= i; j++) next[j] = j * row[j] + row[j - 1];
            row = next;
        }
        return row;
    }

    private static bool DecomposeSequence(ExpressionNode node, string n, string z, ExpressionNode sign, List<(ExpressionNode, int, ExpressionNode)> terms)
    {
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }: return DecomposeSequence(operand, n, z, Ex.Neg(sign), terms);
            case UnaryExpression { Operator: "+", Operand: var operand }: return DecomposeSequence(operand, n, z, sign, terms);
            case BinaryExpression { Operator: "+" } sum: return DecomposeSequence(sum.Left, n, z, sign, terms) && DecomposeSequence(sum.Right, n, z, sign, terms);
            case BinaryExpression { Operator: "-" } difference: return DecomposeSequence(difference.Left, n, z, sign, terms) && DecomposeSequence(difference.Right, n, z, Ex.Neg(sign), terms);
        }
        var factors = new List<ExpressionNode>();
        void Flatten(ExpressionNode x)
        {
            if (x is BinaryExpression { Operator: "*" } m) { Flatten(m.Left); Flatten(m.Right); }
            else factors.Add(x);
        }
        Flatten(node);
        var coefficient = sign;
        var polynomial = RPoly.One;
        var zeroBase = false;
        ExpressionNode @base = Ex.Int(1);
        foreach (var f in factors)
        {
            if (!Ex.Mentions(f, n) && !Ex.Mentions(f, z)) { coefficient = Ex.Mul(coefficient, f); continue; }
            if (Ex.Mentions(f, z)) return false;
            if (RPoly.TryParse(f, n, out var factorPolynomial)) { polynomial = polynomial.Mul(factorPolynomial); continue; }
            if (f is BinaryExpression { Operator: "^" } p)
            {
                if (!Ex.Mentions(p.Left, n) && p.Right is SymbolExpression { Name: var rn } && rn == n)
                {
                    if (Ex.IsZero(p.Left)) { zeroBase = true; continue; }
                    @base = Ex.IsOne(@base) ? p.Left : Ex.Mul(@base, p.Left);
                    continue;
                }
                // a^(p n + q) = a^q (a^p)^n for a rational base and integer p, q.
                if (Ex.TryRational(p.Left, out var shiftedBase) && shiftedBase != Rational.Zero && RPoly.TryParse(p.Right, n, out var exponent) && exponent.Degree == 1
                    && exponent[1].Denominator.IsOne && exponent[0].Denominator.IsOne && BigInteger.Abs(exponent[1].Numerator) <= 64 && BigInteger.Abs(exponent[0].Numerator) <= 64)
                {
                    var step = RationalPower(shiftedBase, (int)exponent[1].Numerator);
                    var offset = RationalPower(shiftedBase, (int)exponent[0].Numerator);
                    coefficient = offset == Rational.One ? coefficient : Ex.Mul(coefficient, Ex.Rat(offset));
                    @base = Ex.IsOne(@base) ? Ex.Rat(step) : Ex.Mul(@base, Ex.Rat(step));
                    continue;
                }
            }
            return false;
        }
        if (polynomial.Degree > 12) return false;
        if (Ex.IsZero(coefficient)) return true;
        if (zeroBase)
        {
            // 0^n is the unit impulse, so n^k 0^n is 1 at n = 0 for k = 0 and vanishes for k > 0.
            if (polynomial[0] != Rational.Zero) terms.Add((polynomial[0] == Rational.One ? coefficient : Ex.Mul(coefficient, Ex.Rat(polynomial[0])), 0, Ex.Int(0)));
            return true;
        }
        for (var k = 0; k <= polynomial.Degree; k++)
        {
            if (polynomial[k] == Rational.Zero) continue;
            terms.Add((polynomial[k] == Rational.One ? coefficient : Ex.Mul(coefficient, Ex.Rat(polynomial[k])), k, @base));
        }
        return true;
    }
}
