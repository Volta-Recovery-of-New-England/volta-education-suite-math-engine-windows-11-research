using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.LinearSystems;

/// <summary>A polynomial with rational coefficients in named symbols (names compare case-sensitively), used to expand equations.</summary>
internal sealed class MPoly
{
    internal const int MaximumDegree = 8;
    internal const int MaximumTerms = 4096;

    private readonly Dictionary<string, (ImmutableSortedDictionary<string, int> Monomial, Rational Coefficient)> _terms;

    private MPoly(Dictionary<string, (ImmutableSortedDictionary<string, int>, Rational)> terms) => _terms = terms;

    public static MPoly Zero => new([]);
    public static MPoly Constant(Rational value) => value == Rational.Zero ? Zero : new(new() { [""] = (ImmutableSortedDictionary.Create<string, int>(StringComparer.Ordinal), value) });
    public static MPoly Symbol(string name) => FromMonomial(ImmutableSortedDictionary.Create<string, int>(StringComparer.Ordinal).Add(name, 1), Rational.One);

    public IEnumerable<(ImmutableSortedDictionary<string, int> Monomial, Rational Coefficient)> Terms => _terms.Values.OrderBy(static t => Key(t.Monomial), StringComparer.Ordinal);
    public bool IsZero => _terms.Count == 0;
    public bool IsConstant => _terms.Count == 0 || (_terms.Count == 1 && _terms.ContainsKey(""));
    public Rational ConstantValue => _terms.TryGetValue("", out var t) ? t.Coefficient : Rational.Zero;
    public IEnumerable<string> Symbols => _terms.Values.SelectMany(static t => t.Monomial.Keys).Distinct(StringComparer.Ordinal);

    private static string Key(ImmutableSortedDictionary<string, int> monomial) => string.Join("\u0001", monomial.Select(static p => $"{p.Key}\u0002{p.Value}"));

    public static MPoly FromMonomial(ImmutableSortedDictionary<string, int> monomial, Rational coefficient)
    {
        if (coefficient == Rational.Zero) return Zero;
        return new(new() { [Key(monomial)] = (monomial, coefficient) });
    }

    public MPoly Add(MPoly other)
    {
        var result = new Dictionary<string, (ImmutableSortedDictionary<string, int>, Rational)>(_terms);
        foreach (var (key, (mono, c)) in other._terms)
        {
            var sum = result.TryGetValue(key, out var existing) ? existing.Item2 + c : c;
            if (sum == Rational.Zero) result.Remove(key); else result[key] = (mono, sum);
        }
        if (result.Count > MaximumTerms) throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"an expanded equation has more than {MaximumTerms} terms");
        return new(result);
    }

    public MPoly Scale(Rational factor) => factor == Rational.Zero ? Zero : new(_terms.ToDictionary(static p => p.Key, p => (p.Value.Monomial, p.Value.Coefficient * factor)));
    public MPoly Neg() => Scale(-Rational.One);
    public MPoly Sub(MPoly other) => Add(other.Neg());

    public MPoly Mul(MPoly other)
    {
        var result = Zero;
        foreach (var (m1, c1) in _terms.Values)
            foreach (var (m2, c2) in other._terms.Values)
            {
                var mono = m1;
                foreach (var (name, e) in m2) mono = mono.SetItem(name, (mono.TryGetValue(name, out var have) ? have : 0) + e);
                if (mono.Values.Sum() > MaximumDegree)
                    throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"an expanded term has degree above {MaximumDegree}");
                result = result.Add(FromMonomial(mono, c1 * c2));
            }
        return result;
    }

    public ExpressionNode ToExpression()
    {
        ExpressionNode? sum = null;
        foreach (var (mono, c) in Terms.OrderByDescending(static t => t.Monomial.Values.Sum()))
        {
            ExpressionNode? product = null;
            foreach (var (name, e) in mono)
            {
                var factor = e == 1 ? Ex.Sym(name) : new BinaryExpression("^", Ex.Sym(name), LiteralExpression.Integer(e));
                product = product is null ? factor : new BinaryExpression("*", product, factor);
            }
            var magnitude = c < Rational.Zero ? -c : c;
            ExpressionNode term = product is null ? Ex.Rat(magnitude) : magnitude == Rational.One ? product : new BinaryExpression("*", Ex.Rat(magnitude), product);
            sum = sum is null ? (c < Rational.Zero ? new UnaryExpression("-", term) : term) : new BinaryExpression(c < Rational.Zero ? "-" : "+", sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    public Rational Evaluate(IReadOnlyDictionary<string, Rational> point)
    {
        var total = Rational.Zero;
        foreach (var (mono, c) in _terms.Values)
        {
            var value = c;
            foreach (var (name, e) in mono) value *= Ex.IntegerPower(point[name], e);
            total += value;
        }
        return total;
    }
}

/// <summary>A term that stops an expression from being a polynomial: a function, a division by a non-constant, a non-integer power.</summary>
internal sealed class NotPolynomial(ExpressionNode term) : Exception("not a polynomial")
{
    public ExpressionNode Term { get; } = term;
}

/// <summary>One accepted equation as a row of A x = b: a coefficient polynomial in the parameters per unknown, and the right-hand side.</summary>
internal sealed record NormalizedRow(int Index, ImmutableArray<MPoly> Coefficients, MPoly RightHandSide);

/// <summary>An equation the normalizer refused, with the term that made it nonlinear.</summary>
internal sealed record RejectedEquation(int Index, string Equation, string Term);

internal sealed record NormalizedSystem(
    ImmutableArray<string> Unknowns,
    ImmutableArray<NormalizedRow> Rows,
    ImmutableArray<RejectedEquation> Rejected,
    ImmutableArray<string> Parameters,
    ImmutableArray<string> MissingUnknowns,
    bool Floating,
    int EquationCount)
{
    public bool HasParameters => Parameters.Length > 0;

    /// <summary>A and b as rationals; only valid when no parameter remains.</summary>
    public (Rational[,] A, Rational[] B) ToRational()
    {
        var a = new Rational[Rows.Length, Unknowns.Length];
        var b = new Rational[Rows.Length];
        for (var i = 0; i < Rows.Length; i++)
        {
            for (var j = 0; j < Unknowns.Length; j++) a[i, j] = Rows[i].Coefficients[j].ConstantValue;
            b[i] = Rows[i].RightHandSide.ConstantValue;
        }
        return (a, b);
    }
}

/// <summary>Reads the arguments of the linear-system calls: equations, unknown lists, matrices and vectors.</summary>
internal static class LinearSystemInput
{
    /// <summary>The most equations, unknowns, rows or columns a call accepts.</summary>
    internal const int MaximumSize = 64;

    internal static bool HasDecimal(ExpressionNode node) => node.TraversePreOrder().Any(static n => n is LiteralExpression { LiteralKind: LiteralKind.Decimal });

    internal static ImmutableArray<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" or "list" or "set", Arguments: var items } ? items : [node];

    internal static ImmutableArray<string> Names(ExpressionNode node, string what)
    {
        var items = Items(node);
        if (items.Any(static i => i is not SymbolExpression))
            throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the {what} must be a name or a vector of names, such as vector(X, Y, Z)");
        var names = items.Select(static i => ((SymbolExpression)i).Name).ToImmutableArray();
        var repeated = names.GroupBy(static n => n, StringComparer.Ordinal).FirstOrDefault(static g => g.Count() > 1);
        if (repeated is not null) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the unknown {repeated.Key} is listed twice");
        if (names.Length > MaximumSize) throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"at most {MaximumSize} unknowns are accepted");
        return names;
    }

    /// <summary>The symbols of the equations in order of first appearance, reading each equation left to right.</summary>
    internal static ImmutableArray<string> FirstAppearance(IEnumerable<ExpressionNode> equations)
    {
        var seen = new List<string>();
        foreach (var e in equations)
            foreach (var n in e.TraversePreOrder())
                if (n is SymbolExpression { Name: var name } && !seen.Contains(name, StringComparer.Ordinal)) seen.Add(name);
        return [.. seen];
    }

    /// <summary>
    /// Expands each equation ℓ = r as ℓ − r, collects it by unknown and accepts it when every unknown has degree at most 1 and no product of unknowns
    /// occurs. Symbols that are not unknowns stay inside the coefficients as parameters. A bare expression e means e = 0.
    /// </summary>
    internal static NormalizedSystem Normalize(ImmutableArray<ExpressionNode> equations, ImmutableArray<string> unknowns)
    {
        if (equations.Length > MaximumSize) throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"at most {MaximumSize} equations are accepted");
        var unknownSet = unknowns.ToHashSet(StringComparer.Ordinal);
        var rows = ImmutableArray.CreateBuilder<NormalizedRow>();
        var rejected = ImmutableArray.CreateBuilder<RejectedEquation>();
        var parameters = new SortedSet<string>(StringComparer.Ordinal);
        var used = new HashSet<string>(StringComparer.Ordinal);
        for (var index = 0; index < equations.Length; index++)
        {
            var equation = equations[index];
            if (equation is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "!=" })
                throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"equation {index + 1} is an inequality, not an equation");
            var difference = equation is BinaryExpression { Operator: "=" or "==", Left: var l, Right: var r } ? new BinaryExpression("-", l, r) : equation;
            MPoly expanded;
            try { expanded = Expand(difference); }
            catch (NotPolynomial stop)
            {
                if (stop.Term.TraversePreOrder().Any(n => n is SymbolExpression { Name: var name } && unknownSet.Contains(name)))
                {
                    rejected.Add(new(index, ReadableMathFormatter.Format(equation), ReadableMathFormatter.Format(stop.Term)));
                    continue;
                }
                throw new LinearSystemRefusal(LinearSystemCodes.NonFieldCoefficients, $"equation {index + 1} has the coefficient {ReadableMathFormatter.Format(stop.Term)}, which is not a rational number or a polynomial in the parameters");
            }

            var coefficients = unknowns.Select(static _ => MPoly.Zero).ToArray();
            var rhs = MPoly.Zero;
            string? nonlinear = null;
            foreach (var (mono, c) in expanded.Terms)
            {
                var inUnknowns = mono.Where(p => unknownSet.Contains(p.Key)).ToList();
                var degree = inUnknowns.Sum(static p => p.Value);
                foreach (var p in mono.Keys) if (!unknownSet.Contains(p)) parameters.Add(p);
                if (degree >= 2)
                {
                    nonlinear ??= string.Join("·", inUnknowns.Select(static p => p.Value == 1 ? p.Key : $"{p.Key}^{p.Value}"));
                    continue;
                }
                var rest = mono;
                foreach (var p in inUnknowns) rest = rest.Remove(p.Key);
                var part = MPoly.FromMonomial(rest, c);
                if (degree == 0) rhs = rhs.Sub(part);
                else
                {
                    var j = unknowns.IndexOf(inUnknowns[0].Key);
                    coefficients[j] = coefficients[j].Add(part);
                    used.Add(inUnknowns[0].Key);
                }
            }
            if (nonlinear is not null)
            {
                rejected.Add(new(index, ReadableMathFormatter.Format(equation), nonlinear));
                continue;
            }
            var row = new NormalizedRow(index, [.. coefficients], rhs);
            CheckReexpansion(difference, row, unknowns, index);
            rows.Add(row);
        }
        var missing = unknowns.Where(u => !used.Contains(u)).ToImmutableArray();
        return new(unknowns, rows.ToImmutable(), rejected.ToImmutable(), [.. parameters], missing, equations.Any(HasDecimal), equations.Length);
    }

    /// <summary>
    /// The invariant of normalization: Σ aⱼxⱼ − b must equal the original left-minus-right side. It is checked at three rational points by evaluating the
    /// original expression directly (no expansion), so a collection error in the normalizer cannot pass.
    /// </summary>
    private static void CheckReexpansion(ExpressionNode difference, NormalizedRow row, ImmutableArray<string> unknowns, int index)
    {
        var symbols = difference.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).Concat(unknowns).Distinct(StringComparer.Ordinal).ToList();
        for (var trial = 0; trial < 3; trial++)
        {
            var point = new Dictionary<string, Rational>(StringComparer.Ordinal);
            for (var k = 0; k < symbols.Count; k++) point[symbols[k]] = new Rational(2 * k + 3 + 5 * trial, k + 2 + trial);
            if (!TryEvaluate(difference, point, out var direct)) continue; // a point on a removable singularity of the typed form; the other points decide
            var normalized = -row.RightHandSide.Evaluate(point);
            for (var j = 0; j < unknowns.Length; j++) normalized += row.Coefficients[j].Evaluate(point) * point[unknowns[j]];
            if (normalized != direct) throw new InvalidOperationException($"Equation {index + 1} did not re-expand to its left-minus-right side.");
        }
    }

    /// <summary>Direct exact evaluation of + − × ÷ and integer powers at a rational point.</summary>
    private static bool TryEvaluate(ExpressionNode node, IReadOnlyDictionary<string, Rational> point, out Rational value)
    {
        value = Rational.Zero;
        if (Ex.TryRational(node, out value)) return true;
        switch (node)
        {
            case SymbolExpression { Name: var name }: return point.TryGetValue(name, out value);
            case UnaryExpression { Operator: "-" or "+", Operand: var o }:
                if (!TryEvaluate(o, point, out var inner)) return false;
                value = ((UnaryExpression)node).Operator == "-" ? -inner : inner; return true;
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } b:
                if (!TryEvaluate(b.Left, point, out var x) || !TryEvaluate(b.Right, point, out var y)) return false;
                if (b.Operator == "/" && y == Rational.Zero) return false;
                value = b.Operator switch { "+" => x + y, "-" => x - y, "*" => x * y, _ => x / y }; return true;
            case BinaryExpression { Operator: "^", Left: var bb, Right: var e } when Ex.TryRational(e, out var k) && k.Denominator.IsOne && BigInteger.Abs(k.Numerator) <= 64:
                if (!TryEvaluate(bb, point, out var bv) || (k.Numerator.Sign < 0 && bv == Rational.Zero)) return false;
                value = Ex.IntegerPower(bv, (int)k.Numerator); return true;
            default: return false;
        }
    }

    /// <summary>Expands + − × ÷-by-constant and natural powers; anything else throws <see cref="NotPolynomial"/> naming the offending term.</summary>
    private static MPoly Expand(ExpressionNode node)
    {
        if (Ex.TryRational(node, out var r)) return MPoly.Constant(r);
        switch (node)
        {
            case SymbolExpression { Name: var name }: return MPoly.Symbol(name);
            case UnaryExpression { Operator: "-", Operand: var o }: return Expand(o).Neg();
            case UnaryExpression { Operator: "+", Operand: var o }: return Expand(o);
            case BinaryExpression { Operator: "+", Left: var l, Right: var rr }: return Expand(l).Add(Expand(rr));
            case BinaryExpression { Operator: "-", Left: var l, Right: var rr }: return Expand(l).Sub(Expand(rr));
            case BinaryExpression { Operator: "*", Left: var l, Right: var rr }: return Expand(l).Mul(Expand(rr));
            case BinaryExpression { Operator: "/", Left: var l, Right: var rr }:
                var divisor = Expand(rr);
                if (!divisor.IsConstant || divisor.IsZero) throw new NotPolynomial(node);
                return Expand(l).Scale(Rational.One / divisor.ConstantValue);
            case BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var k) && k.Denominator.IsOne && k.Numerator.Sign >= 0:
                if (k.Numerator > MPoly.MaximumDegree)
                {
                    var bas = Expand(b);
                    if (bas.IsConstant) throw new NotPolynomial(node); // a huge power of a constant is folded by TryRational when it fits
                    throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"the power {ReadableMathFormatter.Format(node)} has degree above {MPoly.MaximumDegree}");
                }
                var baseValue = Expand(b);
                var result = MPoly.Constant(Rational.One);
                for (var i = 0; i < (int)k.Numerator; i++) result = result.Mul(baseValue);
                return result;
            default: throw new NotPolynomial(node);
        }
    }

    // ---- matrices and vectors ----------------------------------------------------------------------------------------------------------------------

    internal static Rational[,] Matrix(ExpressionNode node, string what)
    {
        if (node is not MatrixExpression m) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the {what} must be a matrix, written matrix(row(…), …)");
        var a = new Rational[m.Rows, m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                a[i, j] = Entry(m[i, j], $"entry ({i + 1}, {j + 1}) of the {what}");
        return a;
    }

    internal static Rational[] Vector(ExpressionNode node, string what, int? length = null)
    {
        ImmutableArray<ExpressionNode> items;
        if (node is FunctionExpression { Name: "vector", Arguments: var v }) items = v;
        else if (node is MatrixExpression { Columns: 1 } column) items = [.. Enumerable.Range(0, column.Rows).Select(i => column[i, 0])];
        else throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the {what} must be a vector, written vector(…)");
        if (length is { } n && items.Length != n)
            throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the {what} has {items.Length} entries but {n} are needed");
        return [.. items.Select((e, i) => Entry(e, $"entry {i + 1} of the {what}"))];
    }

    internal static Rational Entry(ExpressionNode node, string where)
    {
        if (Ex.TryRational(node, out var value)) return value;
        if (node.TraversePreOrder().Any(static n => n is SymbolExpression))
            throw new LinearSystemRefusal(LinearSystemCodes.NonFieldCoefficients, $"{where} is symbolic; a matrix with a parameter is solved by linparam(A, b, a)");
        throw new LinearSystemRefusal(LinearSystemCodes.NonFieldCoefficients, $"{where} is not a rational number, so it does not lie in the field Q this solver works over");
    }

    /// <summary>The variable names x1, …, xn used when a system is given as a matrix.</summary>
    internal static ImmutableArray<string> Indexed(int n) => [.. Enumerable.Range(1, n).Select(static i => $"x{i}")];

    /// <summary>
    /// The double nearest to a rational, ties to even, with a single rounding: the quotient is taken to at least 64 significant bits, a sticky bit records
    /// any remainder, and the one conversion to double then rounds correctly. (Dividing the two parts as doubles rounds twice when either part has more
    /// than 53 bits, which can change the data a floating-point route sees.)
    /// </summary>
    internal static double ToDouble(Rational value)
    {
        if (value == Rational.Zero) return 0;
        var n = BigInteger.Abs(value.Numerator);
        var d = value.Denominator;
        var shift = (int)(66 - (n.GetBitLength() - d.GetBitLength()));
        var scaled = shift >= 0 ? n << shift : n;
        var divisor = shift >= 0 ? d : d << -shift;
        var q = BigInteger.DivRem(scaled, divisor, out var remainder);
        if (!remainder.IsZero) q |= BigInteger.One;
        // round q to 53 significant bits here, ties to even (the sticky bit sits far below the half bit, so it only breaks ties); the BigInteger to double
        // conversion is not relied on to round, since it does not round halfway cases to even
        var drop = (int)q.GetBitLength() - 53;
        var kept = q >> drop;
        var rest = q - (kept << drop);
        var half = BigInteger.One << (drop - 1);
        if (rest > half || (rest == half && !kept.IsEven)) kept += 1;
        var result = Math.ScaleB((double)kept, drop - shift);
        if (result != 0 && Math.Abs(result) < double.Epsilon * (1L << 52)) result = Math.Abs(value.ToDouble()); // subnormal range: precision is already lost there
        return value.Numerator.Sign < 0 ? -result : result;
    }

    /// <summary>Exactly the rational value of a finite double: its binary significand times a power of two.</summary>
    internal static Rational FromDouble(double value)
    {
        if (!double.IsFinite(value)) throw new ArithmeticException("A non-finite number cannot be made exact.");
        if (value == 0) return Rational.Zero;
        var bits = BitConverter.DoubleToInt64Bits(value);
        var negative = bits < 0;
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent = 1; else mantissa |= 1L << 52;
        exponent -= 1075;
        BigInteger numerator = mantissa;
        if (negative) numerator = -numerator;
        return exponent >= 0 ? new Rational(numerator * BigInteger.Pow(2, exponent), BigInteger.One) : new Rational(numerator, BigInteger.Pow(2, -exponent));
    }
}
