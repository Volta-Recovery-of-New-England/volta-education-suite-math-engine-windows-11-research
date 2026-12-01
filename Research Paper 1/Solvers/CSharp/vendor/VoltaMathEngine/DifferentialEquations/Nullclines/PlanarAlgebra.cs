using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using Ex = VoltaMathEngine.Calculus.Ex;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>
/// Exact arithmetic on polynomials in two variables with rational coefficients, written over Q[other][main] with the bivariate polynomial type of the
/// calculus providers: contents, exact division, greatest common divisors by the primitive pseudo-remainder sequence, Yun's square-free decomposition,
/// and resultants. No multivariate irreducible factorization over Q is registered, so <see cref="Decompose"/> certifies irreducibility only where a
/// degree argument proves it (degree one in a variable, or degree two with a non-square discriminant).
/// </summary>
internal static class PlanarAlgebra
{
    internal static SparsePolynomial Variable(string name) => SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [name] = 1 }), Rational.One);

    internal static SparsePolynomial Constant(Rational value) => SparsePolynomial.FromTerm(new PolynomialMonomial(), value);

    /// <summary>True when every monomial uses only the given names.</summary>
    internal static bool OnlyIn(SparsePolynomial p, params string[] names)
        => p.Terms.Keys.All(m => m.Exponents.Keys.All(v => names.Any(n => string.Equals(n, v, StringComparison.OrdinalIgnoreCase))));

    internal static RPoly Univariate(SparsePolynomial p, string variable) => p.IsZero ? RPoly.Zero : new RPoly(p.CoefficientList(variable).Reverse());

    internal static SparsePolynomial FromUnivariate(RPoly p, string variable)
    {
        var result = SparsePolynomial.Zero;
        for (var i = 0; i <= p.Degree; i++)
            if (p[i] != Rational.Zero)
                result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(i == 0 ? null : new Dictionary<string, int> { [variable] = i }), p[i]));
        return result;
    }

    /// <summary>The polynomial as a polynomial in <paramref name="main"/> whose coefficients are univariate in <paramref name="other"/>.</summary>
    internal static BiPoly ToBi(SparsePolynomial p, string main, string other)
    {
        if (p.IsZero) return BiPoly.Zero;
        var degree = Math.Max(0, p.DegreeIn(main));
        return new BiPoly(Enumerable.Range(0, degree + 1).Select(k => Univariate(p.CoefficientOf(main, k), other)));
    }

    internal static SparsePolynomial FromBi(BiPoly b, string main, string other)
    {
        var result = SparsePolynomial.Zero;
        for (var k = 0; k <= b.Degree; k++)
        {
            if (b[k].IsZero) continue;
            var power = k == 0 ? Constant(Rational.One) : SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [main] = k }), Rational.One);
            result = result.Add(FromUnivariate(b[k], other).Multiply(power));
        }
        return result;
    }

    // ---- BiPoly arithmetic -----------------------------------------------------------------------------------------------------------------------

    internal static BiPoly Multiply(BiPoly a, BiPoly b)
    {
        if (a.IsZero || b.IsZero) return BiPoly.Zero;
        var c = Enumerable.Repeat(RPoly.Zero, a.Degree + b.Degree + 1).ToArray();
        for (var i = 0; i <= a.Degree; i++)
            for (var j = 0; j <= b.Degree; j++)
                c[i + j] = c[i + j].Add(a[i].Mul(b[j]));
        return new BiPoly(c);
    }

    internal static BiPoly DerivativeMain(BiPoly a) => new(a.Coefficients.Skip(1).Select((c, i) => c.Scale(new Rational(i + 1, 1))));

    internal static RPoly Content(BiPoly a) => a.IsZero ? RPoly.Zero : a.Coefficients.Aggregate(RPoly.Zero, static (g, c) => RPoly.Gcd(g, c));

    internal static BiPoly Primitive(BiPoly a)
    {
        if (a.IsZero) return a;
        var content = Content(a);
        var p = a.ExactDivideBy(content);
        // Fix the sign and scale: integer coefficients with gcd 1 and a positive leading coefficient.
        return Normalize(p);
    }

    /// <summary>Scales to integer coefficients with gcd 1 and a positive leading coefficient of the leading coefficient.</summary>
    internal static BiPoly Normalize(BiPoly a)
    {
        if (a.IsZero) return a;
        var all = a.Coefficients.SelectMany(static c => c.Coefficients).Where(static r => r != Rational.Zero).ToList();
        var lcm = all.Aggregate(BigInteger.One, static (l, r) => l / BigInteger.GreatestCommonDivisor(l, r.Denominator) * r.Denominator);
        var gcd = all.Aggregate(BigInteger.Zero, (g, r) => BigInteger.GreatestCommonDivisor(g, r.Numerator * (lcm / r.Denominator)));
        var scale = new Rational(lcm, gcd);
        if (a.Lead.Lead.Numerator.Sign < 0) scale = -scale;
        return new BiPoly(a.Coefficients.Select(c => c.Scale(scale)));
    }

    /// <summary>a / b when b divides a exactly in Q[other][main]; throws otherwise.</summary>
    internal static BiPoly ExactDivide(BiPoly a, BiPoly b)
    {
        if (b.IsZero) throw new DivideByZeroException();
        var remainder = a;
        var quotient = Enumerable.Repeat(RPoly.Zero, Math.Max(0, a.Degree - b.Degree + 1)).ToArray();
        while (!remainder.IsZero && remainder.Degree >= b.Degree)
        {
            var k = remainder.Degree - b.Degree;
            var q = AmpPoly.ExactDivide(remainder.Lead, b.Lead);
            quotient[k] = quotient[k].Add(q);
            remainder = remainder.Sub(b.ShiftUp(k).ScaleBy(q));
        }
        if (!remainder.IsZero) throw new InvalidOperationException("exact bivariate division left a remainder");
        return new BiPoly(quotient);
    }

    /// <summary>
    /// The greatest common divisor in Q[other][main], normalized: the gcd of the contents times the primitive gcd. The primitive part is first tested
    /// by specialization: if h divides both, then h(a, ·) divides both specializations, and its degree in main is kept when the leading coefficients do
    /// not vanish at a. So a specialization whose univariate gcd is constant proves the primitive gcd is 1. Otherwise the primitive pseudo-remainder
    /// sequence runs under a size and time limit.
    /// </summary>
    internal static BiPoly Gcd(BiPoly a, BiPoly b)
    {
        if (a.IsZero) return Normalize(b);
        if (b.IsZero) return Normalize(a);
        var content = RPoly.Gcd(Content(a), Content(b));
        var u = Primitive(a);
        var v = Primitive(b);
        BiPoly g;
        if (u.Degree == 0 || v.Degree == 0 || SpecializedDegree(u, v) == 0) g = new BiPoly([RPoly.One]);
        else
        {
            if (u.Degree < v.Degree) (u, v) = (v, u);
            var clock = System.Diagnostics.Stopwatch.StartNew();
            while (true)
            {
                var r = BiPoly.PseudoRemainder(u, v);
                if (r.IsZero) { g = v; break; }
                if (r.Degree == 0) { g = new BiPoly([RPoly.One]); break; }
                u = v;
                v = Primitive(r);
                if (clock.Elapsed.TotalSeconds > GcdSeconds || Bits(v) > GcdBits)
                    throw new NullclineRefusal(NullclineCodes.ResourceLimited,
                        $"the bivariate gcd stopped: its remainder sequence passed {GcdBits} bits per coefficient or {GcdSeconds} s; no multivariate gcd provider is registered");
            }
        }
        return Normalize(g.ScaleBy(content));
    }

    // ---- size limits ----------------------------------------------------------------------------------------------------------------------------
    // Exact elimination grows fast with degree: the resultant of two dense curves of degree n has degree n² and coefficients of about n² log n bits,
    // and isolating its real roots with Sturm sequences costs roughly degree⁴ × bits². These limits refuse before the expensive step, so a request
    // that would run for minutes is refused in milliseconds with resource-limited.

    /// <summary>The largest total degree of a numerator or denominator.</summary>
    internal const int MaxDegree = 48;

    /// <summary>The largest Bezout bound deg f · deg g of a pair that is eliminated exactly.</summary>
    internal const int MaxBezout = 144;

    /// <summary>The largest degree⁴ × bits² of a univariate polynomial whose real roots are isolated exactly.</summary>
    internal const double MaxRootCost = 2e8;

    internal static void CheckDegree(params SparsePolynomial[] polynomials)
    {
        foreach (var p in polynomials)
            if (p.TotalDegree > MaxDegree)
                throw new NullclineRefusal(NullclineCodes.ResourceLimited, $"a polynomial of total degree {p.TotalDegree} exceeds the limit {MaxDegree} for exact planar analysis");
    }

    internal static void CheckBezout(SparsePolynomial f, SparsePolynomial g)
    {
        var bound = (long)Math.Max(1, f.TotalDegree) * Math.Max(1, g.TotalDegree);
        if (bound > MaxBezout)
            throw new NullclineRefusal(NullclineCodes.ResourceLimited, $"the Bezout bound {bound} of the pair exceeds the limit {MaxBezout} for exact elimination");
    }

    /// <summary>Refuses when isolating the real roots of p would cost more than <see cref="MaxRootCost"/>; the size is measured on the integer-primitive form.</summary>
    internal static void CheckRootCost(RPoly p)
    {
        if (p.Degree < 2) return;
        var nonzero = p.Coefficients.Where(static c => c != Rational.Zero).ToList();
        var lcm = nonzero.Aggregate(BigInteger.One, static (l, r) => l / BigInteger.GreatestCommonDivisor(l, r.Denominator) * r.Denominator);
        var bits = nonzero.Select(r => BigInteger.Abs(r.Numerator * (lcm / r.Denominator)).GetBitLength()).Max();
        var cost = Math.Pow(p.Degree, 4) * Math.Pow(Math.Max(1, bits), 2);
        if (cost > MaxRootCost)
            throw new NullclineRefusal(NullclineCodes.ResourceLimited,
                $"isolating the real roots of a degree-{p.Degree} eliminant with {bits}-bit coefficients exceeds the exact root-isolation limit");
    }

    internal const double GcdSeconds = 3;
    internal const long GcdBits = 4096;

    /// <summary>The largest numerator or denominator size in bits among the coefficients.</summary>
    internal static long Bits(BiPoly a) => a.Coefficients.SelectMany(static c => c.Coefficients).Select(static r => Math.Max(BigInteger.Abs(r.Numerator).GetBitLength(), r.Denominator.GetBitLength())).DefaultIfEmpty(0).Max();

    /// <summary>Euclid's algorithm over Q with every remainder made monic, which keeps the coefficients small.</summary>
    private static RPoly MonicGcd(RPoly a, RPoly b)
    {
        a = a.Monic(); b = b.Monic();
        while (!b.IsZero) (a, b) = (b, a.DivRem(b).Remainder.Monic());
        return a;
    }

    /// <summary>The smallest degree in main of gcd(u(a, ·), v(a, ·)) over a few integer points a where neither leading coefficient vanishes.</summary>
    private static int SpecializedDegree(BiPoly u, BiPoly v)
    {
        var best = int.MaxValue;
        var tried = 0;
        for (var k = 0; k < 40 && tried < 3 && best > 0; k++)
        {
            var at = new Rational(k % 2 == 0 ? k / 2 + 1 : -(k / 2 + 1), 1);
            if (u.Lead.Evaluate(at) == Rational.Zero || v.Lead.Evaluate(at) == Rational.Zero) continue;
            tried++;
            var su = new RPoly(u.Coefficients.Select(c => c.Evaluate(at)));
            var sv = new RPoly(v.Coefficients.Select(c => c.Evaluate(at)));
            best = Math.Min(best, MonicGcd(su, sv).Degree);
        }
        return best;
    }

    // ---- SparsePolynomial wrappers -----------------------------------------------------------------------------------------------------------------

    internal static SparsePolynomial Gcd(SparsePolynomial a, SparsePolynomial b, string x, string y)
        => FromBi(Gcd(ToBi(a, y, x), ToBi(b, y, x)), y, x);

    internal static SparsePolynomial ExactDivide(SparsePolynomial a, SparsePolynomial b, string x, string y)
        => FromBi(ExactDivide(ToBi(a, y, x), ToBi(b, y, x)), y, x);

    internal static bool IsConstant(SparsePolynomial p) => p.TotalDegree <= 0;

    /// <summary>Integer coefficients with gcd 1, and positive leading coefficient in y (then in x).</summary>
    internal static SparsePolynomial Normalize(SparsePolynomial p, string x, string y) => p.IsZero ? p : FromBi(Normalize(ToBi(p, y, x)), y, x);

    internal static bool Same(SparsePolynomial a, SparsePolynomial b, string x, string y) => Normalize(a, x, y).Subtract(Normalize(b, x, y)).IsZero;

    /// <summary>Res_y(f, g) as a univariate polynomial in x, up to a nonzero constant factor (made monic), from the subresultant chain provider.</summary>
    internal static RPoly ResultantIn(SparsePolynomial f, SparsePolynomial g, string eliminate, string keep)
    {
        CheckBezout(f, g);
        var r = ExactPoint.Resultant(ToBi(f, eliminate, keep), ToBi(g, eliminate, keep));
        return r.Monic();
    }

    /// <summary>The real roots of a univariate polynomial with multiplicities, as exact points.</summary>
    internal static List<(ExactPoint Point, int Multiplicity)> RealRoots(RPoly p)
    {
        var result = new List<(ExactPoint, int)>();
        if (p.Degree < 1) return result;
        CheckRootCost(p);
        var analysis = PolynomialRealRoots.Analyze(FromUnivariate(p, ExactPoint.Variable), ExactPoint.Variable, CasResourceProfile.Standard);
        if (!analysis.Complete) throw new NullclineRefusal(NullclineCodes.ResourceLimited, $"real root isolation did not finish: {analysis.IncompleteReason}");
        foreach (var root in analysis.Roots) result.Add((ExactPoint.Of(root), root.Multiplicity));
        result.Sort(static (a, b) => a.Item1.CompareTo(b.Item1));
        return result;
    }

    /// <summary>The sign of a univariate polynomial at an exact point.</summary>
    internal static int SignAt(RPoly p, ExactPoint at) => p.IsZero ? 0 : at.SignOf(FromUnivariate(p, ExactPoint.Variable), ExactPoint.Variable);

    /// <summary>p with variable <paramref name="v"/> replaced by the rational c.</summary>
    internal static SparsePolynomial Substitute(SparsePolynomial p, string v, Rational c) => p.Compose(v, Constant(c));

    /// <summary>A square root of p in Q[t] when p is a perfect square there (leading coefficient a rational square, every square-free multiplicity even).</summary>
    internal static RPoly? SquareRoot(RPoly p)
    {
        if (p.IsZero) return RPoly.Zero;
        if (!TryRationalSquareRoot(p.Lead, out var root)) return null;
        if (p.Degree == 0) return RPoly.Const(root);
        var result = RPoly.Const(root);
        foreach (var (part, multiplicity) in PolynomialFactoring.SquareFree(p.Monic()))
        {
            if (multiplicity % 2 != 0) return null;
            result = result.Mul(part.Pow(multiplicity / 2));
        }
        return result;
    }

    internal static bool TryRationalSquareRoot(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (value.Numerator.Sign < 0) return false;
        if (!TryIntegerSquareRoot(value.Numerator, out var n) || !TryIntegerSquareRoot(value.Denominator, out var d)) return false;
        root = new Rational(n, d);
        return true;
    }

    private static bool TryIntegerSquareRoot(BigInteger value, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value.Sign < 0) return false;
        if (value.IsZero) return true;
        var x = (BigInteger)Math.Sqrt((double)value);
        while (x * x > value) x--;
        while ((x + 1) * (x + 1) <= value) x++;
        root = x;
        return x * x == value;
    }

    // ---- decomposition into components ------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The real zero set of F as a list of pieces with multiplicity: vertical lines x = c from the content in y, horizontal lines y = c from the content
    /// in x, and the square-free pieces of the primitive part, split further when a quadratic in one variable has a square discriminant. The pieces are
    /// made pairwise coprime, so a curve listed twice is merged. Products and powers written by the user are split first.
    /// </summary>
    internal static List<PlaneComponent> Decompose(ExpressionNode expression, SparsePolynomial whole, string x, string y)
    {
        var components = new List<PlaneComponent>();
        foreach (var (poly, multiplicity) in CoprimePieces(expression, whole, x, y)) components.AddRange(Classify(poly, multiplicity, x, y));
        return Merge(components, x, y);
    }

    /// <summary>
    /// The pairwise coprime square-free pieces of F with their multiplicities: the user's written product and power factors when they multiply back to
    /// F, each split by <see cref="SquareFreePieces"/>, then refined by gcds. Their product without multiplicities is the square-free part of F.
    /// </summary>
    internal static List<(SparsePolynomial Poly, int Multiplicity)> CoprimePieces(ExpressionNode expression, SparsePolynomial whole, string x, string y)
    {
        var factors = new List<(SparsePolynomial Poly, int Multiplicity)>();
        SplitProduct(expression, 1, factors);
        if (factors.Count == 0 || factors.Any(f => !OnlyIn(f.Poly, x, y))) factors = [(whole, 1)];
        // Check that the user factors multiply back to the polynomial; otherwise use the expanded polynomial.
        var product = factors.Aggregate(Constant(Rational.One), (p, f) => p.Multiply(f.Poly.Power(f.Multiplicity)));
        if (!Same(product, whole, x, y)) factors = [(whole, 1)];

        var pieces = new List<(SparsePolynomial Poly, int Multiplicity)>();
        foreach (var (poly, multiplicity) in factors)
            foreach (var (piece, m) in SquareFreePieces(poly, x, y))
                pieces.Add((piece, m * multiplicity));
        return CoprimeBase(pieces, x, y);
    }

    private static void SplitProduct(ExpressionNode node, int multiplicity, List<(SparsePolynomial, int)> output)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                SplitProduct(product.Left, multiplicity, output);
                SplitProduct(product.Right, multiplicity, output);
                return;
            case BinaryExpression { Operator: "^", Right: var exponent } power when Ex.TryRational(exponent, out var e) && e.Denominator.IsOne && e.Numerator.Sign > 0 && e.Numerator <= 64:
                SplitProduct(power.Left, multiplicity * (int)e.Numerator, output);
                return;
            case UnaryExpression { Operator: "-", Operand: var operand }:
                SplitProduct(operand, multiplicity, output);
                return;
        }
        if (SparsePolynomial.TryFromExpression(node, out var p) && !IsConstant(p)) output.Add((p, multiplicity));
    }

    /// <summary>The content in y (univariate in x), the content in x of the rest (univariate in y), and Yun's square-free decomposition of the primitive part.</summary>
    internal static List<(SparsePolynomial Poly, int Multiplicity)> SquareFreePieces(SparsePolynomial f, string x, string y)
    {
        var result = new List<(SparsePolynomial, int)>();
        if (IsConstant(f)) return result;
        var inY = ToBi(f, y, x);
        var contentX = Content(inY);
        foreach (var (part, m) in PolynomialFactoring.SquareFree(contentX.Monic())) result.Add((FromUnivariate(part, x), m));
        var rest = FromBi(Primitive(inY), y, x);
        var inX = ToBi(rest, x, y);
        var contentY = Content(inX);
        foreach (var (part, m) in PolynomialFactoring.SquareFree(contentY.Monic())) result.Add((FromUnivariate(part, y), m));
        var primitive = Primitive(ToBi(FromBi(Primitive(inX), x, y), y, x));
        if (primitive.Degree < 1) return result;
        // Yun over Q[x][y]
        var derivative = DerivativeMain(primitive);
        var g = Gcd(primitive, derivative);
        var c = ExactDivide(primitive, g);
        var d = ExactDivide(derivative, g).Sub(DerivativeMain(c));
        for (var i = 1; c.Degree > 0 && i <= 64; i++)
        {
            var a = Gcd(c, d);
            if (a.Degree > 0) result.Add((FromBi(a, y, x), i));
            c = ExactDivide(c, a);
            d = ExactDivide(d, a).Sub(DerivativeMain(c));
        }
        return result;
    }

    /// <summary>Refines a list of pieces into pairwise coprime pieces with summed multiplicities.</summary>
    private static List<(SparsePolynomial Poly, int Multiplicity)> CoprimeBase(List<(SparsePolynomial Poly, int Multiplicity)> pieces, string x, string y)
    {
        var list = pieces.Where(p => !IsConstant(p.Poly)).Select(p => (Normalize(p.Poly, x, y), p.Multiplicity)).ToList();
        for (var guard = 0; guard < 400; guard++)
        {
            var changed = false;
            for (var i = 0; i < list.Count && !changed; i++)
                for (var j = i + 1; j < list.Count && !changed; j++)
                {
                    var (a, ma) = list[i];
                    var (b, mb) = list[j];
                    if (Same(a, b, x, y)) { list[i] = (a, ma + mb); list.RemoveAt(j); changed = true; break; }
                    var g = Gcd(a, b, x, y);
                    if (IsConstant(g)) continue;
                    var next = new List<(SparsePolynomial, int)> { (g, ma + mb) };
                    var ra = ExactDivide(a, g, x, y);
                    var rb = ExactDivide(b, g, x, y);
                    if (!IsConstant(ra)) next.Add((Normalize(ra, x, y), ma));
                    if (!IsConstant(rb)) next.Add((Normalize(rb, x, y), mb));
                    list.RemoveAt(j);
                    list.RemoveAt(i);
                    list.AddRange(next.Select(n => (Normalize(n.Item1, x, y), n.Item2)));
                    changed = true;
                }
            if (!changed) return list;
        }
        throw new NullclineRefusal(NullclineCodes.ResourceLimited, "the pieces of the zero set could not be made coprime within the step limit");
    }

    /// <summary>Turns one square-free piece into real components.</summary>
    private static IEnumerable<PlaneComponent> Classify(SparsePolynomial p, int multiplicity, string x, string y)
    {
        var dx = p.DegreeIn(x);
        var dy = p.DegreeIn(y);
        if (dy <= 0 || dx <= 0)
        {
            // Univariate: one line per real root.
            var variable = dy <= 0 ? x : y;
            var shape = dy <= 0 ? ComponentShape.VerticalLine : ComponentShape.HorizontalLine;
            foreach (var (root, m) in RealRoots(Univariate(p, variable)))
                yield return new PlaneComponent(LineThrough(variable, root), multiplicity * m, shape, root, true, p);
            yield break;
        }
        if (p.TotalDegree == 1) { yield return new PlaneComponent(p, multiplicity, ComponentShape.Line, null, true, p); yield break; }
        if (dy == 1 || dx == 1) { yield return new PlaneComponent(p, multiplicity, ComponentShape.Curve, null, true, p); yield break; }
        foreach (var (main, other) in new[] { (y, x), (x, y) })
        {
            if (p.DegreeIn(main) != 2) continue;
            var b = ToBi(p, main, other);
            var discriminant = b[1].Mul(b[1]).Sub(b[2].Mul(b[0]).Scale(new Rational(4, 1)));
            var root = SquareRoot(discriminant);
            if (root is null) { yield return new PlaneComponent(p, multiplicity, ComponentShape.Curve, null, true, p); yield break; }
            // p = a·(main − r₁)(main − r₂) over Q(other): factors 2a·main + b ∓ s, primitive parts.
            foreach (var sign in new[] { 1, -1 })
            {
                var factor = Primitive(new BiPoly([b[1].Sub(root.Scale(new Rational(sign, 1))), b[2].Scale(new Rational(2, 1))]));
                foreach (var c in Classify(FromBi(factor, main, other), multiplicity, x, y)) yield return c;
            }
            yield break;
        }
        yield return new PlaneComponent(p, multiplicity, ComponentShape.Curve, null, false, p);
    }

    private static List<PlaneComponent> Merge(List<PlaneComponent> components, string x, string y)
    {
        var result = new List<PlaneComponent>();
        foreach (var c in components)
        {
            var index = result.FindIndex(r => r.Constant is not null || c.Constant is not null
                ? r.Shape == c.Shape && r.Constant is not null && c.Constant is not null && r.Constant.Same(c.Constant)
                : Same(r.Polynomial, c.Polynomial, x, y));
            if (index >= 0) result[index] = result[index] with { Multiplicity = result[index].Multiplicity + c.Multiplicity };
            else result.Add(c with { Polynomial = Normalize(c.Polynomial, x, y) });
        }
        return result;
    }

    /// <summary>v − c for a rational c; for an algebraic c the defining polynomial of c in v (its only real role is display and comparison).</summary>
    private static SparsePolynomial LineThrough(string variable, ExactPoint c)
    {
        if (c.Rational is { } r) return Variable(variable).Subtract(Constant(r));
        return c.Algebraic.DefiningPolynomial.Compose(ExactPoint.Variable, Variable(variable));
    }

    // ---- text --------------------------------------------------------------------------------------------------------------------------------------

    internal static string Display(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    /// <summary>Expressions with more nodes than this are used as written: the general simplifier's cost grows too fast on long expressions.</summary>
    internal const int MaxSimplifyNodes = 200;

    /// <summary>The general simplifier for an expression of at most <see cref="MaxSimplifyNodes"/> nodes; a longer one is returned unchanged, which is always valid.</summary>
    internal static ExpressionNode SimplifyBounded(ExpressionNode node) => Ex.NodeCount(node) > MaxSimplifyNodes ? node : Ex.SimplifyKeeping(node, []);

    internal static string Display(SparsePolynomial p) => Display(p.ToDisplayExpression());

    /// <summary>"lhs = rhs" with the constant term moved to the right.</summary>
    internal static string Equation(SparsePolynomial p)
    {
        var constant = p.Terms.TryGetValue(new PolynomialMonomial(), out var c) ? c : Rational.Zero;
        var lhs = p.Subtract(Constant(constant));
        if (lhs.IsZero) return Display(p) + " = 0";
        return Display(lhs) + " = " + PolynomialRealRoots.Describe(-constant);
    }
}

internal enum ComponentShape { VerticalLine, HorizontalLine, Line, Curve }

/// <summary>
/// One real component of a zero set: a vertical or horizontal line at an exact constant, a line, or a curve given by a square-free polynomial
/// (<see cref="IrreducibilityCertified"/> says whether it is proven irreducible over Q). <see cref="Source"/> is the square-free piece it came from.
/// </summary>
internal sealed record PlaneComponent(SparsePolynomial Polynomial, int Multiplicity, ComponentShape Shape, ExactPoint? Constant, bool IrreducibilityCertified, SparsePolynomial Source)
{
    internal string Text(string x, string y) => Shape switch
    {
        ComponentShape.VerticalLine => $"{x} = {Constant!.Text}",
        ComponentShape.HorizontalLine => $"{y} = {Constant!.Text}",
        _ => PlanarAlgebra.Equation(Polynomial),
    };

    internal string Kind => Shape switch
    {
        ComponentShape.VerticalLine => "vertical line",
        ComponentShape.HorizontalLine => "horizontal line",
        ComponentShape.Line => "line",
        _ => "curve",
    };
}
