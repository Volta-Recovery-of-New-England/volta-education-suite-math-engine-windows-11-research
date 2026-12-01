using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// Calculator calls for the complex Airy functions, the exponential integrals, the Lambert W function, the polylogarithm, the elliptic integrals and the
/// Jacobi elliptic functions. Arguments may be complex, for example <c>spellk(2 + i)</c>. A value is returned as a + b*i, and every answer lists its
/// convention, its status and its method. Where a function has a cut, an optional last word <c>above</c> or <c>below</c> picks the side. A refusal starts with its code.
/// </summary>
internal static class NamedFunctionOperations
{
    internal const string Airy = "named-airy";
    internal const string AiryZero = "named-airy-zero";
    internal const string E1 = "named-exponential-integral-e1";
    internal const string En = "named-exponential-integral-en";
    internal const string Ei = "named-exponential-integral-ei";
    internal const string LogIntegral = "named-logarithmic-integral";
    internal const string LambertW = "named-lambert-w";
    internal const string Polylog = "named-polylogarithm";
    internal const string EllipticK = "named-elliptic-k";
    internal const string EllipticE = "named-elliptic-e";
    internal const string EllipticPi = "named-elliptic-pi";
    internal const string EllipticF = "named-elliptic-f-incomplete";
    internal const string EllipticEIncomplete = "named-elliptic-e-incomplete";
    internal const string EllipticPiIncomplete = "named-elliptic-pi-incomplete";
    internal const string CarlsonForm = "named-carlson";
    internal const string Jacobi = "named-jacobi";
    internal const string Theta = "named-theta";
    internal const string SineCosine = "named-sine-cosine-integral";
    internal const string Fresnel = "named-fresnel";
    internal const string Clausen = "named-clausen";
    internal const string MittagLeffler = "named-mittag-leffler";
    internal const string Weierstrass = "named-weierstrass";
    internal const string WeierstrassLattice = "named-weierstrass-lattice";
    internal const string WeierstrassInvariants = "named-weierstrass-invariants";
    internal const string WeierstrassPeriods = "named-weierstrass-periods";

    private static readonly EvaluationContext Context = new(EvaluationIntent.Exact, 15, 2, DomainPreference: EvaluationDomainPreference.ComplexCapable);

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        Op(Airy, "spairy", "Airy function Ai, Ai', Bi or Bi' at a complex point: spairy(ai, z), spairy(aip, z), spairy(bi, z), spairy(bip, z)", 2, 2, a => Airy_(a)),
        Op(AiryZero, "spairyzero", "The k-th zero of Ai or Bi on the negative real axis: spairyzero(ai, k) or spairyzero(bi, k)", 2, 2, a => AiryZero_(a)),
        Op(E1, "spe1", "Exponential integral E1(z) at a complex point, with an optional side on the negative real axis: spe1(z) or spe1(z, above)", 1, 2, a => Rendered(ExponentialIntegrals.E1(Z(a, 0), Side(a, 1)))),
        Op(En, "spen", "Generalized exponential integral E_p(z) for a real or complex order p: spen(p, z) or spen(p, z, below)", 2, 3, a => Rendered(ExponentialIntegrals.Ep(Z(a, 0), Z(a, 1), Side(a, 2)))),
        Op(Ei, "spei", "Exponential integral Ei(z) at a complex point: spei(z)", 1, 1, a => Rendered(ExponentialIntegrals.Ei(Z(a, 0)))),
        Op(LogIntegral, "spli", "Logarithmic integral li(x) for real x > 0: spli(x)", 1, 1, a => Rendered(ExponentialIntegrals.Li(R(a, 0)))),
        Op(LambertW, "splambertw", "Lambert W on branch k, with an optional side on a cut: splambertw(z), splambertw(z, k) or splambertw(z, k, above)", 1, 3, a => Rendered(LambertWFunction.W(Z(a, 0), a.Length > 1 ? Long(a, 1, "branch-index") : 0, Side(a, 2)))),
        Op(Polylog, "sppolylog", "Polylogarithm Li_s(z) for complex order s and complex z: sppolylog(s, z) or sppolylog(s, z, above)", 2, 3, a => Rendered(Polylogarithm.Li(Z(a, 0), Z(a, 1), Side(a, 2)))),
        Op(EllipticK, "spellk", "Complete elliptic integral of the first kind K(m), parameter m = k^2: spellk(m) or spellk(m, above)", 1, 2, a => Rendered(EllipticIntegrals.K(Z(a, 0), Side(a, 1)))),
        Op(EllipticE, "spelle", "Complete elliptic integral of the second kind E(m), parameter m = k^2: spelle(m)", 1, 2, a => Rendered(EllipticIntegrals.E(Z(a, 0), Side(a, 1)))),
        Op(EllipticPi, "spellpi", "Complete elliptic integral of the third kind Pi(n | m), parameter m = k^2: spellpi(n, m)", 2, 3, a => Rendered(EllipticIntegrals.Pi(Z(a, 0), Z(a, 1), Side(a, 2)))),
        Op(EllipticF, "spellf", "Incomplete elliptic integral of the first kind F(phi | m) for real phi: spellf(phi, m)", 2, 3, a => Rendered(EllipticIntegrals.F(R(a, 0), Z(a, 1), Side(a, 2)))),
        Op(EllipticEIncomplete, "spelleinc", "Incomplete elliptic integral of the second kind E(phi | m) for real phi: spelleinc(phi, m)", 2, 3, a => Rendered(EllipticIntegrals.E(R(a, 0), Z(a, 1), Side(a, 2)))),
        Op(EllipticPiIncomplete, "spellpiinc", "Incomplete elliptic integral of the third kind Pi(n; phi | m) for real phi: spellpiinc(n, phi, m)", 3, 4, a => Rendered(EllipticIntegrals.Pi(Z(a, 0), R(a, 1), Z(a, 2), Side(a, 3)))),
        Op(CarlsonForm, "spcarlson", "Carlson symmetric form: spcarlson(rf, x, y, z), spcarlson(rd, x, y, z), spcarlson(rj, x, y, z, p) or spcarlson(rc, x, y)", 3, 5, a => CarlsonForm_(a)),
        Op(Jacobi, "spjacobi", "Jacobi elliptic function with real or complex parameter m = k^2: spjacobi(sn, u, m), spjacobi(cn, u, m), spjacobi(dn, u, m) or spjacobi(am, u, m)", 3, 3, a => Jacobi_(a)),
        Op(Theta, "sptheta", "Jacobi theta functions and modular forms, which are not available yet and are refused", 0, 8, _ => NamedValue.Refuse("provider-missing:theta-and-modular-forms", "Theta functions and modular forms belong to a later group of work and no provider is registered for them.")),
        Op(SineCosine, "spsici", "Sine or cosine integral at a complex point: spsici(si, z), spsici(ci, z), spsici(shi, z) or spsici(chi, z); Ci and Chi take an optional side on the negative real axis: spsici(ci, -2, above)", 2, 3, a => SineCosine_(a)),
        Op(Fresnel, "spfresnel", "Fresnel integral S or C at a complex point, normalization pi t^2/2 unless the last word is unscaled (t^2): spfresnel(s, z), spfresnel(c, z) or spfresnel(s, z, unscaled)", 2, 3, a => Fresnel_(a)),
        Op(Clausen, "spclausen", "Clausen function Cl2 at a real or complex point, with an optional side on the lines Re z = 2 pi k: spclausen(x) or spclausen(z, above)", 1, 2, a => Rendered(ClausenFunction.Cl2(Z(a, 0), Side(a, 1)))),
        Op(MittagLeffler, "spml", "Mittag-Leffler function E_{alpha,beta}(z) for alpha > 0: spml(alpha, beta, z)", 3, 3, a => Rendered(MittagLefflerFunction.Value(R(a, 0), R(a, 1), Z(a, 2)))),
        Op(Weierstrass, "spweier", "Weierstrass function from the invariants g2 and g3: spweier(p, g2, g3, z), spweier(pp, g2, g3, z), spweier(zeta, g2, g3, z) or spweier(sigma, g2, g3, z)", 4, 4, a => Rendered(WeierstrassFunctions.FromInvariants(WeierKind(a), Z(a, 1), Z(a, 2), Z(a, 3)))),
        Op(WeierstrassLattice, "spweierhalf", "Weierstrass function from the half-periods w1 and w3, with Im(w3/w1) > 0: spweierhalf(p, w1, w3, z), and likewise pp, zeta and sigma", 4, 4, a => Rendered(WeierstrassFunctions.FromHalfPeriods(WeierKind(a), Z(a, 1), Z(a, 2), Z(a, 3)))),
        Op(WeierstrassInvariants, "spweierinv", "A quantity of the lattice with half-periods w1 and w3: spweierinv(g2, w1, w3), g3, eta1, eta3, delta, e1, e2 or e3", 3, 3, a => Rendered(WeierstrassFunctions.OfHalfPeriods(Word(a, 0, "g2", "g3", "eta1", "eta3", "delta", "e1", "e2", "e3"), Z(a, 1), Z(a, 2)))),
        Op(WeierstrassPeriods, "spweierperiods", "A quantity of the lattice with invariants g2 and g3: spweierperiods(omega1, g2, g3), omega3, eta1, eta3, delta, e1, e2 or e3", 3, 3, a => Rendered(WeierstrassFunctions.OfInvariants(Word(a, 0, "omega1", "omega3", "eta1", "eta3", "delta", "e1", "e2", "e3"), Z(a, 1), Z(a, 2)))),
    ];

    private static WeierstrassKind WeierKind(ImmutableArray<ExpressionNode> a) => Word(a, 0, "p", "pp", "zeta", "sigma") switch
    {
        "p" => WeierstrassKind.P,
        "pp" => WeierstrassKind.PPrime,
        "zeta" => WeierstrassKind.Zeta,
        _ => WeierstrassKind.Sigma,
    };

    private static NamedValue SineCosine_(ImmutableArray<ExpressionNode> a)
    {
        var kind = Word(a, 0, "si", "ci", "shi", "chi");
        var z = Z(a, 1);
        var side = Side(a, 2);
        return kind switch
        {
            "si" => SineCosineIntegrals.Si(z),
            "shi" => SineCosineIntegrals.Shi(z),
            "ci" => SineCosineIntegrals.Ci(z, side),
            _ => SineCosineIntegrals.Chi(z, side),
        };
    }

    private static NamedValue Fresnel_(ImmutableArray<ExpressionNode> a)
    {
        var kind = Word(a, 0, "s", "c");
        var normalization = a.Length > 2 ? (Word(a, 2, "unscaled") == "unscaled" ? FresnelNormalization.Unscaled : FresnelNormalization.PiOverTwo) : FresnelNormalization.PiOverTwo;
        return kind == "s" ? FresnelIntegrals.S(Z(a, 1), normalization) : FresnelIntegrals.C(Z(a, 1), normalization);
    }

    private static (string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler) Op(string operation, string call, string description, int minimum, int maximum, Func<ImmutableArray<ExpressionNode>, NamedValue> body)
        => (operation, description, (expression, _) => expression is FunctionExpression f && f.Name == call && f.Arguments.Length >= minimum && f.Arguments.Length <= maximum
            ? Run(operation, () => body(f.Arguments))
            : SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} argument{(maximum == 1 ? "" : "s")}.", operation));

    private static SymbolicResult Run(string operation, Func<NamedValue> body)
    {
        try
        {
            var value = body();
            if (value.IsRefusal) return SymbolicResult.Failed(value.Refusal!, operation) with { Notes = value.Notes.Count > 0 ? value.Notes : null };
            if (!double.IsFinite(value.Value.Real) || !double.IsFinite(value.Value.Imaginary)) return SymbolicResult.Failed("resource-limited: The value is not a finite double.", operation);
            return SymbolicResult.Evaluated(Write(value.Value), operation) with { Rules = ["double-precision-special-function"], Notes = value.Notes };
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static NamedValue Rendered(NamedValue value) => value;

    private static ExpressionNode Write(Complex z)
    {
        if (z.Imaginary == 0) return NumericalOperations.Number(z.Real);
        var imaginary = Math.Abs(z.Imaginary) == 1 ? (ExpressionNode)Ex.Sym("i") : Ex.Mul(NumericalOperations.Number(Math.Abs(z.Imaginary)), Ex.Sym("i"));
        if (z.Real == 0) return z.Imaginary < 0 ? new UnaryExpression("-", imaginary) : imaginary;
        return z.Imaginary < 0 ? Ex.Sub(NumericalOperations.Number(z.Real), imaginary) : Ex.Add(NumericalOperations.Number(z.Real), imaginary);
    }

    private static Complex Z(ImmutableArray<ExpressionNode> args, int index)
    {
        if (index >= args.Length) throw new ArgumentException("invalid:arguments: A required argument is missing.");
        var result = new NumericalEvaluator().Evaluate(args[index], Context);
        if (result.Value is not { } value) throw new ArgumentException("invalid:argument: Each argument must be a real or complex number.");
        var z = value.Kind == NumericKind.Complex ? value.ComplexValue : new Complex(value.ToDouble(), 0);
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) throw new ArgumentException("invalid:argument: Each argument must be finite.");
        return z;
    }

    private static double R(ImmutableArray<ExpressionNode> args, int index)
        => Z(args, index) is { Imaginary: 0 } z ? z.Real : throw new ArgumentException("invalid:argument: This argument must be real.");

    private static int Int(ImmutableArray<ExpressionNode> args, int index, string what)
    {
        var z = Z(args, index);
        return z.Imaginary == 0 && z.Real == Math.Floor(z.Real) && Math.Abs(z.Real) <= 10_000_000
            ? (int)z.Real
            : throw new ArgumentException($"invalid:{what}: The {what.Replace('-', ' ')} must be an integer.");
    }

    /// <summary>An integer argument anywhere in the range of a long (below 2^63 in magnitude, or exactly -2^63).</summary>
    private static long Long(ImmutableArray<ExpressionNode> args, int index, string what)
    {
        var z = Z(args, index);
        return z.Imaginary == 0 && z.Real == Math.Floor(z.Real) && z.Real >= -9.223372036854775808e18 && z.Real < 9.223372036854775808e18
            ? (long)z.Real
            : throw new ArgumentException($"invalid:{what}: The {what.Replace('-', ' ')} must be an integer that fits in a 64-bit signed integer.");
    }

    private static CutSide Side(ImmutableArray<ExpressionNode> args, int index)
    {
        if (index >= args.Length) return CutSide.None;
        return args[index] is SymbolExpression { Name: var name } && name is "above" or "below"
            ? (name == "above" ? CutSide.Above : CutSide.Below)
            : throw new ArgumentException("invalid:side: The last argument may only be above or below.");
    }

    private static string Word(ImmutableArray<ExpressionNode> args, int index, params string[] allowed)
        => args[index] is SymbolExpression { Name: var name } && allowed.Contains(name)
            ? name
            : throw new ArgumentException($"invalid:kind: The first argument must be one of {string.Join(", ", allowed)}.");

    private static NamedValue Airy_(ImmutableArray<ExpressionNode> a)
    {
        var z = Z(a, 1);
        return Word(a, 0, "ai", "aip", "bi", "bip") switch
        {
            "ai" => ComplexAiryFunctions.Ai(z),
            "aip" => ComplexAiryFunctions.AiPrime(z),
            "bi" => ComplexAiryFunctions.Bi(z),
            _ => ComplexAiryFunctions.BiPrime(z),
        };
    }

    private static NamedValue AiryZero_(ImmutableArray<ExpressionNode> a)
    {
        var kind = Word(a, 0, "ai", "bi");
        var k = Int(a, 1, "zero-index");
        return kind == "ai" ? ComplexAiryFunctions.AiZero(k) : ComplexAiryFunctions.BiZero(k);
    }

    private static NamedValue CarlsonForm_(ImmutableArray<ExpressionNode> a)
    {
        var kind = Word(a, 0, "rf", "rd", "rj", "rc");
        var need = kind switch { "rj" => 5, "rc" => 3, _ => 4 };
        if (a.Length != need) throw new ArgumentException($"invalid:arguments: spcarlson({kind}, ...) takes {need - 1} numbers after the kind.");
        return kind switch
        {
            "rf" => CarlsonIntegrals.RF(Z(a, 1), Z(a, 2), Z(a, 3)),
            "rd" => CarlsonIntegrals.RD(Z(a, 1), Z(a, 2), Z(a, 3)),
            "rj" => CarlsonIntegrals.RJ(Z(a, 1), Z(a, 2), Z(a, 3), Z(a, 4)),
            _ => CarlsonIntegrals.RC(Z(a, 1), Z(a, 2)),
        };
    }

    private static NamedValue Jacobi_(ImmutableArray<ExpressionNode> a)
    {
        var kind = Word(a, 0, "sn", "cn", "dn", "am");
        return kind switch
        {
            "sn" => JacobiFunctions.Sn(Z(a, 1), Z(a, 2)),
            "cn" => JacobiFunctions.Cn(Z(a, 1), Z(a, 2)),
            "dn" => JacobiFunctions.Dn(Z(a, 1), Z(a, 2)),
            _ => JacobiFunctions.Am(Z(a, 1), Z(a, 2)),
        };
    }
}
