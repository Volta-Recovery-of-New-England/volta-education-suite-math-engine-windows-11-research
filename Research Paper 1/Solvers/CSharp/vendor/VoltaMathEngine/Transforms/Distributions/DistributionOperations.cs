using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>
/// Calculator calls for generalized functions on the real line: <c>distnorm</c>, <c>distd</c>, <c>distpair</c>, <c>distft</c>, <c>distift</c>, <c>distmul</c>,
/// <c>distconv</c> and <c>distcomp</c>. The Fourier convention is F(ω) = ∫ f(t) exp(−i ω t) dt, with inverse f(t) = (1/2π) ∫ F(ω) exp(i ω t) dω. Algebra on
/// distributions is exact; a pairing with a test function is floating point. A refusal starts with its code.
/// </summary>
internal static class DistributionOperations
{
    internal const string NormalFormOperation = "distribution-normal-form";
    internal const string DerivativeOperation = "distribution-derivative";
    internal const string PairingOperation = "distribution-pairing";
    internal const string FourierOperation = "distribution-fourier";
    internal const string InverseFourierOperation = "distribution-inverse-fourier";
    internal const string ProductOperation = "distribution-product";
    internal const string ConvolutionOperation = "distribution-convolution";
    internal const string CompositionOperation = "distribution-delta-composition";

    internal const string Convention = "Fourier convention: F(ω) = ∫ f(t) exp(−i ω t) dt, so F[T′] = i ω F[T], F[1] = 2π δ and F[δ] = 1. The inverse is f(t) = (1/2π) ∫ F(ω) exp(i ω t) dω.";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (NormalFormOperation, "A generalized function reduced to its normal form: delta, principal value, finite part, Heaviside, sign and |x|^λ terms with smooth multipliers", (e, _) => Run(e, "distnorm", NormalFormOperation, 1, 1, Normal)),
        (DerivativeOperation, "Distributional derivative of a generalized function, once or n times: H′ = δ, sign′ = 2δ, Pf(1/x^k)′ = −k Pf(1/x^(k+1))", (e, _) => Run(e, "distd", DerivativeOperation, 1, 2, Derivative)),
        (PairingOperation, "The pairing of a generalized function with a Gaussian-type test function, by quadrature and exact point evaluation", (e, _) => Run(e, "distpair", PairingOperation, 2, 2, Pairing)),
        (FourierOperation, "Fourier transform of a tempered generalized function, F(ω) = ∫ f(t) exp(−i ω t) dt, checked by the pairing identity", (e, _) => Run(e, "distft", FourierOperation, 1, 1, args => Transform(args, false))),
        (InverseFourierOperation, "Inverse Fourier transform of a tempered generalized function F given in x, f(w) = (1/2π) ∫ F(x) exp(i x w) dx, written in w", (e, _) => Run(e, "distift", InverseFourierOperation, 1, 1, args => Transform(args, true))),
        (ProductOperation, "Product of two generalized functions, defined when one is smooth or both are step functions, and refused otherwise", (e, _) => Run(e, "distmul", ProductOperation, 2, 2, Product)),
        (ConvolutionOperation, "Convolution of two generalized functions when one is a finite combination of point masses and their derivatives", (e, _) => Run(e, "distconv", ConvolutionOperation, 2, 2, Convolution)),
        (CompositionOperation, "delta composed with a function g: the sum of delta at each simple real zero over |g′|, for a polynomial g with rational zeros", (e, _) => Run(e, "distcomp", CompositionOperation, 1, 1, Composition)),
    ];

    internal static readonly string[] CallNames = ["distnorm", "distd", "distpair", "distft", "distift", "distmul", "distconv", "distcomp"];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int minimum, int maximum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || call.Name != name || call.Arguments.Length < minimum || call.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} or {maximum}")} argument{(maximum == 1 ? "" : "s")}.", operation);
        try
        {
            return body(call.Arguments);
        }
        catch (DistributionRefusal refusal)
        {
            return SymbolicResult.Failed(refusal.Message, operation);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or DivideByZeroException or NotSupportedException)
        {
            return SymbolicResult.Failed($"{DistributionCodes.InputForm}: {exception.Message}", operation);
        }
    }

    private static SymbolicResult Exact(string operation, ExpressionNode answer, params string[] notes)
        => ApproximationOperations.Report(operation, answer, ApproximationStatus.Exact, notes);

    private static string VariableOf(IEnumerable<ExpressionNode> nodes)
    {
        var names = nodes.SelectMany(n => n.TraversePreOrder().OfType<SymbolExpression>()).Select(s => s.Name).Where(n => n is not ("i" or "e" or "pi")).Distinct().ToList();
        if (names.Count == 0) return "x";
        if (names.Count == 1) return names[0];
        throw new DistributionRefusal(DistributionCodes.InputForm, $"A distribution may depend on one variable; these arguments mention {string.Join(", ", names)}.");
    }

    private static SymbolicResult Normal(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(args[0], x);
        return Exact(NormalFormOperation, DistributionSyntax.Write(d, x), "Terms are collected at each center: a smooth factor times delta is expanded by the Leibniz rule, and a polynomial times a finite part lowers its power.");
    }

    private static SymbolicResult Derivative(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args.Take(1));
        var order = 1;
        if (args.Length == 2)
        {
            if (!Ex.TryRational(args[1], out var n) || !n.Denominator.IsOne || n.Numerator < 0 || n.Numerator > 64)
                throw new DistributionRefusal(DistributionCodes.InputForm, "The derivative order must be an integer from 0 to 64.");
            order = (int)n.Numerator;
        }
        var d = DistributionSyntax.Read(args[0], x).Derivative(order);
        return Exact(DerivativeOperation, DistributionSyntax.Write(d, x), "The derivative is taken in the sense of distributions: ⟨T′, φ⟩ = −⟨T, φ′⟩, so a jump of size c contributes c δ.");
    }

    private static SymbolicResult Product(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(args[0], x).Multiply(DistributionSyntax.Read(args[1], x));
        return Exact(ProductOperation, DistributionSyntax.Write(d, x), "A smooth factor times a distribution is always defined; the product of two step functions is the pointwise product.");
    }

    private static SymbolicResult Convolution(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(args[0], x).Convolve(DistributionSyntax.Read(args[1], x));
        return Exact(ConvolutionOperation, DistributionSyntax.Write(d, x), "One factor has compact support (a combination of point masses), so T * δ^(m)(x − a) = T^(m)(x − a).");
    }

    private static SymbolicResult Composition(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(Ex.Fn("delta", args[0]), x);
        return Exact(CompositionOperation, DistributionSyntax.Write(d, x), "δ(g(x)) = Σ δ(x − xᵢ) / |g′(xᵢ)| over the simple real zeros xᵢ of g.");
    }

    private static SymbolicResult Transform(ImmutableArray<ExpressionNode> args, bool inverse)
    {
        var operation = inverse ? InverseFourierOperation : FourierOperation;
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(args[0], x);
        var result = inverse ? d.InverseFourier() : d.Fourier();
        var notes = new List<string> { Convention, "The result is written in the variable w." };
        var status = ApproximationStatus.Exact;
        // Independent check: ⟨FT, φ⟩ must equal ⟨T, Fφ⟩ for a test function φ (for the inverse, ⟨F⁻¹T, φ⟩ = (1/2π) ⟨T, Fφ(−·)⟩).
        var phi = SchwartzFunction.Parse(new Parsing.MathExpressionParser().Parse("exp(-x^2/2)*(1+x/3)").Expression!, "x");
        var transformed = phi.Fourier();
        PairingResult left, right;
        if (!inverse)
        {
            left = DistributionPairing.Pair(result, phi);
            right = DistributionPairing.Pair(d, transformed);
        }
        else
        {
            left = DistributionPairing.Pair(result, phi);
            var reflected = new SchwartzFunction(transformed.Terms.Select(t => t with { Lin = ComplexRational.Zero - t.Lin, P = t.P.Dilate(-Rational.One) }));
            right = DistributionPairing.Pair(d, reflected);
            right = right with { Value = right.Value / (2 * Math.PI) };
        }
        var scale = 1 + Complex.Abs(left.Value) + Complex.Abs(right.Value);
        var difference = Complex.Abs(left.Value - right.Value);
        if (difference <= 1e-7 * scale)
            notes.Add($"Checked by the pairing identity ⟨F T, φ⟩ = ⟨T, F φ⟩ with φ(x) = e^(−x²/2)(1 + x/3): the two sides differ by {difference.ToString("G3", CultureInfo.InvariantCulture)}.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"The pairing identity ⟨F T, φ⟩ = ⟨T, F φ⟩ failed for φ(x) = e^(−x²/2)(1 + x/3): the two sides differ by {difference.ToString("G3", CultureInfo.InvariantCulture)}.");
        }
        return ApproximationOperations.Report(operation, DistributionSyntax.Write(result, "w"), status, notes);
    }

    private static SymbolicResult Pairing(ImmutableArray<ExpressionNode> args)
    {
        var x = VariableOf(args);
        var d = DistributionSyntax.Read(args[0], x);
        var phi = SchwartzFunction.Parse(args[1], x);
        var pairing = DistributionPairing.Pair(d, phi);
        var value = pairing.Value;
        var notes = new List<string>
        {
            "⟨T, φ⟩ is exact point evaluation for delta terms and quadrature for the other kernels, with a finite part computed as ⟨PV, φ^(k−1)⟩ / (k − 1)!.",
        };
        if (pairing.ErrorEstimate > 0) notes.Add($"Largest quadrature error estimate: {pairing.ErrorEstimate.ToString("G3", CultureInfo.InvariantCulture)}.");
        var re = value.Real;
        var im = value.Imaginary;
        if (Math.Abs(im) <= 1e-13 * Math.Max(1e-300, Complex.Abs(value))) { im = 0; notes.Add("An imaginary part below 1e-13 relative was rounding noise and was dropped."); }
        if (Math.Abs(re) <= 1e-13 * Math.Max(1e-300, Complex.Abs(value))) { re = 0; notes.Add("A real part below 1e-13 relative was rounding noise and was dropped."); }
        ExpressionNode answer = im == 0 ? Ex.Literal(re) : re == 0 ? Ex.Mul(Ex.Literal(im), Ex.Sym("i")) : Ex.Add(Ex.Literal(re), Ex.Mul(Ex.Literal(im), Ex.Sym("i")));
        return ApproximationOperations.Report(PairingOperation, answer, pairing.Status, notes);
    }
}
