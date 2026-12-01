using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>A dense univariate polynomial with exact rational coefficients, lowest degree first. Used by the antiderivative strategies for division, factoring and partial fractions.</summary>
internal sealed class RPoly
{
    internal const int MaxParsedDegree = 48;

    private readonly Rational[] _c;

    internal RPoly(IEnumerable<Rational> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1] == Rational.Zero) list.RemoveAt(list.Count - 1);
        _c = [.. list];
    }

    internal static RPoly Zero { get; } = new([]);
    internal static RPoly One { get; } = new([Rational.One]);
    internal static RPoly X { get; } = new([Rational.Zero, Rational.One]);
    internal static RPoly Const(Rational value) => new([value]);

    internal int Degree => _c.Length - 1;
    internal bool IsZero => _c.Length == 0;
    internal Rational Lead => _c.Length == 0 ? Rational.Zero : _c[^1];
    internal Rational this[int index] => index >= 0 && index < _c.Length ? _c[index] : Rational.Zero;
    internal IReadOnlyList<Rational> Coefficients => _c;
    internal bool IsConstant => _c.Length <= 1;

    internal RPoly Add(RPoly other)
    {
        var length = Math.Max(_c.Length, other._c.Length);
        return new(Enumerable.Range(0, length).Select(i => this[i] + other[i]));
    }

    internal RPoly Sub(RPoly other)
    {
        var length = Math.Max(_c.Length, other._c.Length);
        return new(Enumerable.Range(0, length).Select(i => this[i] - other[i]));
    }

    internal RPoly Neg() => Scale(-Rational.One);
    internal RPoly Scale(Rational factor) => new(_c.Select(c => c * factor));

    internal RPoly Mul(RPoly other)
    {
        if (IsZero || other.IsZero) return Zero;
        var result = new Rational[_c.Length + other._c.Length - 1];
        Array.Fill(result, Rational.Zero);
        for (var i = 0; i < _c.Length; i++)
            for (var j = 0; j < other._c.Length; j++)
                result[i + j] += _c[i] * other._c[j];
        return new(result);
    }

    internal RPoly Pow(int exponent)
    {
        var result = One;
        for (var i = 0; i < exponent; i++) result = result.Mul(this);
        return result;
    }

    /// <summary>Division with remainder; the divisor must be nonzero.</summary>
    internal (RPoly Quotient, RPoly Remainder) DivRem(RPoly divisor)
    {
        if (divisor.IsZero) throw new DivideByZeroException();
        var remainder = _c.ToArray();
        if (Degree < divisor.Degree) return (Zero, this);
        var quotient = new Rational[Degree - divisor.Degree + 1];
        Array.Fill(quotient, Rational.Zero);
        for (var k = quotient.Length - 1; k >= 0; k--)
        {
            var factor = remainder[k + divisor.Degree] / divisor.Lead;
            quotient[k] = factor;
            if (factor == Rational.Zero) continue;
            for (var j = 0; j <= divisor.Degree; j++) remainder[k + j] -= factor * divisor._c[j];
        }
        return (new(quotient), new(remainder.Take(divisor.Degree)));
    }

    internal RPoly Derivative() => new(_c.Skip(1).Select((c, i) => c * new Rational(i + 1, 1)));

    internal RPoly Antiderivative() => new(new[] { Rational.Zero }.Concat(_c.Select((c, i) => c / new Rational(i + 1, 1))));

    internal Rational Evaluate(Rational x)
    {
        var result = Rational.Zero;
        for (var i = _c.Length - 1; i >= 0; i--) result = result * x + _c[i];
        return result;
    }

    internal RPoly Monic() => IsZero ? this : Scale(Rational.One / Lead);

    internal static RPoly Gcd(RPoly a, RPoly b)
    {
        while (!b.IsZero) (a, b) = (b, a.DivRem(b).Remainder);
        return a.Monic();
    }

    internal bool SameAs(RPoly other) => _c.Length == other._c.Length && _c.Zip(other._c).All(p => p.First == p.Second);

    /// <summary>Reads an expression as a polynomial in the variable with rational coefficients; anything else is not a polynomial.</summary>
    internal static bool TryParse(ExpressionNode node, string variable, out RPoly polynomial)
    {
        polynomial = Zero;
        if (Ex.TryRational(node, out var constant)) { polynomial = Const(constant); return true; }
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == variable: polynomial = X; return true;
            case UnaryExpression { Operator: "-", Operand: var operand } when TryParse(operand, variable, out var inner): polynomial = inner.Neg(); return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryParse(sum.Left, variable, out var l) && TryParse(sum.Right, variable, out var r):
                polynomial = sum.Operator == "+" ? l.Add(r) : l.Sub(r); return true;
            case BinaryExpression { Operator: "*" } product when TryParse(product.Left, variable, out var l) && TryParse(product.Right, variable, out var r):
                if (l.Degree + r.Degree > MaxParsedDegree) return false;
                polynomial = l.Mul(r); return true;
            case BinaryExpression { Operator: "/" } quotient when TryParse(quotient.Left, variable, out var l) && Ex.TryRational(quotient.Right, out var d) && d != Rational.Zero:
                polynomial = l.Scale(Rational.One / d); return true;
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator.IsOne && e.Numerator.Sign >= 0 && e.Numerator <= MaxParsedDegree
                && TryParse(power.Left, variable, out var b):
                if (b.Degree * (int)e.Numerator > MaxParsedDegree) return false;
                polynomial = b.Pow((int)e.Numerator); return true;
            default: return false;
        }
    }

    internal ExpressionNode ToExpression(string variable)
    {
        ExpressionNode? result = null;
        for (var i = Degree; i >= 0; i--)
        {
            var c = _c[i];
            if (c == Rational.Zero) continue;
            var magnitude = c < Rational.Zero ? -c : c;
            ExpressionNode term = i == 0 ? Ex.Rat(magnitude) : Ex.Mul(Ex.Rat(magnitude), i == 1 ? Ex.Sym(variable) : Ex.Pow(Ex.Sym(variable), i));
            var negative = c < Rational.Zero;
            result = result is null ? negative ? Ex.Neg(term) : term : negative ? Ex.Sub(result, term) : Ex.Add(result, term);
        }
        return result ?? Ex.Int(0);
    }
}

/// <summary>A monic irreducible-over-the-rationals (or at least not further split here) factor and its multiplicity.</summary>
internal sealed record PolyFactor(RPoly Poly, int Multiplicity);

/// <summary>
/// A factorization over the rationals into a leading coefficient, linear factors from rational roots, and quadratic factors. Anything that is not
/// split into those is reported in <see cref="Unfactored"/>, never guessed.
/// </summary>
internal sealed record PolyFactorization(Rational Lead, ImmutableArray<PolyFactor> Factors, ImmutableArray<PolyFactor> Unfactored);

internal static class PolynomialFactoring
{
    private const int TrialDivisionLimit = 2_000_000;
    private const int MaximumCandidates = 20_000;

    internal static PolyFactorization Factor(RPoly polynomial)
    {
        if (polynomial.IsZero) throw new ArgumentException("Zero has no factorization.", nameof(polynomial));
        var lead = polynomial.Lead;
        var monic = polynomial.Monic();
        var factors = new List<PolyFactor>();
        var unfactored = new List<PolyFactor>();
        foreach (var (part, multiplicity) in SquareFree(monic))
        {
            var rest = part;
            while (rest.Degree >= 1 && TryFindRationalRoot(rest, out var root))
            {
                var linear = new RPoly([-root, Rational.One]);
                factors.Add(new(linear, multiplicity));
                rest = rest.DivRem(linear).Quotient;
            }
            switch (rest.Degree)
            {
                case <= 0: break;
                case 2: factors.Add(new(rest, multiplicity)); break;
                case 4 when TrySplitBiquadratic(rest, out var first, out var second):
                    factors.Add(new(first, multiplicity)); factors.Add(new(second, multiplicity)); break;
                default: unfactored.Add(new(rest, multiplicity)); break;
            }
        }
        return new(lead, Merge(factors), [.. unfactored]);
    }

    private static ImmutableArray<PolyFactor> Merge(List<PolyFactor> factors)
    {
        var merged = new List<PolyFactor>();
        foreach (var factor in factors)
        {
            var index = merged.FindIndex(m => m.Poly.SameAs(factor.Poly));
            if (index >= 0) merged[index] = merged[index] with { Multiplicity = merged[index].Multiplicity + factor.Multiplicity };
            else merged.Add(factor);
        }
        return [.. merged.OrderBy(f => f.Poly.Degree).ThenBy(f => f.Poly[0].Numerator.ToString(), StringComparer.Ordinal)];
    }

    /// <summary>Yun's square-free decomposition of a monic polynomial: the product of part_i^i.</summary>
    internal static List<(RPoly Part, int Multiplicity)> SquareFree(RPoly monic)
    {
        var parts = new List<(RPoly, int)>();
        if (monic.Degree < 1) return parts;
        var derivative = monic.Derivative();
        var a0 = RPoly.Gcd(monic, derivative);
        var b = monic.DivRem(a0).Quotient;
        var c = derivative.DivRem(a0).Quotient;
        var d = c.Sub(b.Derivative());
        for (var i = 1; b.Degree > 0 && i <= 64; i++)
        {
            var a = RPoly.Gcd(b, d);
            if (a.Degree > 0) parts.Add((a, i));
            b = b.DivRem(a).Quotient;
            c = d.DivRem(a).Quotient;
            d = c.Sub(b.Derivative());
        }
        return parts;
    }

    private static bool TryFindRationalRoot(RPoly polynomial, out Rational root)
    {
        root = Rational.Zero;
        if (polynomial[0] == Rational.Zero) return true;
        var denominators = polynomial.Coefficients.Select(c => c.Denominator).Aggregate(BigInteger.One, Lcm);
        var integers = polynomial.Coefficients.Select(c => c.Numerator * (denominators / c.Denominator)).ToArray();
        var constantTerm = BigInteger.Abs(integers[0]);
        var leadingTerm = BigInteger.Abs(integers[^1]);
        if (!TryDivisors(constantTerm, out var numerators) || !TryDivisors(leadingTerm, out var divisors)) return false;
        if ((long)numerators.Count * divisors.Count * 2 > MaximumCandidates) return false;
        foreach (var p in numerators)
            foreach (var q in divisors)
                foreach (var sign in new[] { 1, -1 })
                {
                    var candidate = new Rational(p * sign, q);
                    if (polynomial.Evaluate(candidate) == Rational.Zero) { root = candidate; return true; }
                }
        return false;
    }

    private static BigInteger Lcm(BigInteger a, BigInteger b) => a / BigInteger.GreatestCommonDivisor(a, b) * b;

    private static bool TryDivisors(BigInteger value, out List<BigInteger> divisors)
    {
        divisors = [BigInteger.One];
        if (value.IsOne) return true;
        var remaining = value;
        var primes = new List<(BigInteger Prime, int Power)>();
        for (BigInteger p = 2; p <= TrialDivisionLimit && p * p <= remaining; p += p == 2 ? 1 : 2)
        {
            var power = 0;
            while ((remaining % p).IsZero) { remaining /= p; power++; }
            if (power > 0) primes.Add((p, power));
        }
        if (remaining > 1)
        {
            if (remaining > (BigInteger)TrialDivisionLimit * TrialDivisionLimit) return false;
            primes.Add((remaining, 1));
        }
        foreach (var (prime, power) in primes)
        {
            var next = new List<BigInteger>();
            var factor = BigInteger.One;
            for (var i = 0; i <= power; i++) { next.AddRange(divisors.Select(d => d * factor)); factor *= prime; }
            divisors = next;
            if (divisors.Count > MaximumCandidates) return false;
        }
        return true;
    }

    /// <summary>x^4 + p x^2 + q = (x^2 + a x + b)(x^2 - a x + b) or (x^2 + r)(x^2 + s) with rational r, s, a, b.</summary>
    private static bool TrySplitBiquadratic(RPoly quartic, out RPoly first, out RPoly second)
    {
        first = second = RPoly.Zero;
        if (quartic[1] != Rational.Zero || quartic[3] != Rational.Zero)
        {
            return false;
        }
        var p = quartic[2];
        var q = quartic[0];
        var discriminant = p * p - new Rational(4, 1) * q;
        if (TryRationalSquareRoot(discriminant, out var root))
        {
            var r = (p + root) / new Rational(2, 1);
            var s = (p - root) / new Rational(2, 1);
            first = new RPoly([r, Rational.Zero, Rational.One]);
            second = new RPoly([s, Rational.Zero, Rational.One]);
            return true;
        }
        if (TryRationalSquareRoot(q, out var rootQ))
            foreach (var b in new[] { rootQ, -rootQ })
            {
                var aSquared = new Rational(2, 1) * b - p;
                if (aSquared > Rational.Zero && TryRationalSquareRoot(aSquared, out var a))
                {
                    first = new RPoly([b, a, Rational.One]);
                    second = new RPoly([b, -a, Rational.One]);
                    return true;
                }
            }
        return false;
    }

    internal static bool TryRationalSquareRoot(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (value < Rational.Zero) return false;
        if (!TryIntegerSquareRoot(value.Numerator, out var n) || !TryIntegerSquareRoot(value.Denominator, out var d)) return false;
        root = new Rational(n, d);
        return true;
    }

    internal static bool TryIntegerSquareRoot(BigInteger value, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value.Sign < 0) return false;
        if (value.IsZero) return true;
        var x = (BigInteger)Math.Sqrt((double)value);
        for (var guess = BigInteger.Max(BigInteger.Zero, x - 2); guess <= x + 2; guess++)
            if (guess * guess == value) { root = guess; return true; }
        return false;
    }
}

/// <summary>Exact Gaussian elimination over the rationals. A system is solved only when its solution is unique.</summary>
internal static class RationalLinearSystem
{
    internal static bool TrySolve(Rational[,] matrix, Rational[] rightHandSide, out Rational[] solution)
    {
        var rows = matrix.GetLength(0);
        var columns = matrix.GetLength(1);
        solution = [];
        var a = new Rational[rows, columns + 1];
        for (var i = 0; i < rows; i++)
        {
            for (var j = 0; j < columns; j++) a[i, j] = matrix[i, j];
            a[i, columns] = rightHandSide[i];
        }
        var pivotRow = 0;
        var pivotColumns = new int[columns];
        Array.Fill(pivotColumns, -1);
        for (var column = 0; column < columns && pivotRow < rows; column++)
        {
            var pivot = -1;
            for (var i = pivotRow; i < rows; i++)
                if (a[i, column] != Rational.Zero) { pivot = i; break; }
            if (pivot < 0) continue;
            if (pivot != pivotRow)
                for (var j = 0; j <= columns; j++) (a[pivot, j], a[pivotRow, j]) = (a[pivotRow, j], a[pivot, j]);
            var inverse = Rational.One / a[pivotRow, column];
            for (var j = 0; j <= columns; j++) a[pivotRow, j] *= inverse;
            for (var i = 0; i < rows; i++)
            {
                if (i == pivotRow || a[i, column] == Rational.Zero) continue;
                var factor = a[i, column];
                for (var j = 0; j <= columns; j++) a[i, j] -= factor * a[pivotRow, j];
            }
            pivotColumns[column] = pivotRow;
            pivotRow++;
        }
        for (var i = pivotRow; i < rows; i++)
            if (a[i, columns] != Rational.Zero) return false;
        if (pivotColumns.Any(p => p < 0)) return false;
        solution = new Rational[columns];
        for (var column = 0; column < columns; column++) solution[column] = a[pivotColumns[column], columns];
        return true;
    }
}

/// <summary>One partial-fraction term: numerator over factor^power, with the numerator of lower degree than the factor.</summary>
internal sealed record PartialFractionTerm(RPoly Numerator, RPoly Factor, int Power);

internal static class PartialFractionDecomposition
{
    internal const int MaximumDenominatorDegree = 16;

    /// <summary>Splits numerator/denominator into a polynomial quotient plus terms over powers of the denominator's factors. Fails when the denominator has factors that are not split.</summary>
    internal static bool TryDecompose(RPoly numerator, RPoly denominator, out RPoly quotient, out List<PartialFractionTerm> terms, out string reason, bool keepUnfactored = false)
    {
        quotient = RPoly.Zero;
        terms = [];
        reason = "";
        if (denominator.IsZero) { reason = "The denominator is zero."; return false; }
        if (denominator.Degree > MaximumDenominatorDegree) { reason = "The denominator degree exceeds the supported bound."; return false; }
        var (q, remainder) = numerator.DivRem(denominator);
        quotient = q;
        if (remainder.IsZero) return true;
        var factorization = PolynomialFactoring.Factor(denominator);
        if (keepUnfactored && factorization.Unfactored.Length > 0)
            factorization = factorization with { Factors = factorization.Factors.AddRange(factorization.Unfactored), Unfactored = [] };
        if (factorization.Unfactored.Length > 0) { reason = "The denominator has a factor of degree greater than two that is not split over the rationals."; return false; }
        var monicDenominator = denominator.Monic();
        var scaled = remainder.Scale(Rational.One / factorization.Lead);

        var basis = new List<(RPoly Polynomial, RPoly Factor, int Power, int Index)>();
        foreach (var factor in factorization.Factors)
            for (var k = 1; k <= factor.Multiplicity; k++)
            {
                var cofactor = monicDenominator.DivRem(factor.Poly.Pow(k)).Quotient;
                for (var j = 0; j < factor.Poly.Degree; j++) basis.Add((cofactor.Mul(RPoly.X.Pow(j)), factor.Poly, k, j));
            }
        var size = monicDenominator.Degree;
        if (basis.Count != size) { reason = "The factor degrees do not add up to the denominator degree."; return false; }
        var matrix = new Rational[size, size];
        for (var column = 0; column < size; column++)
            for (var row = 0; row < size; row++)
                matrix[row, column] = basis[column].Polynomial[row];
        var right = Enumerable.Range(0, size).Select(i => scaled[i]).ToArray();
        if (!RationalLinearSystem.TrySolve(matrix, right, out var solved)) { reason = "The partial-fraction system has no unique solution."; return false; }

        var grouped = new Dictionary<(string, int), (RPoly Factor, int Power, Rational[] Coefficients)>();
        for (var i = 0; i < basis.Count; i++)
        {
            var key = (string.Join(",", basis[i].Factor.Coefficients), basis[i].Power);
            if (!grouped.TryGetValue(key, out var entry)) entry = (basis[i].Factor, basis[i].Power, Enumerable.Repeat(Rational.Zero, basis[i].Factor.Degree).ToArray());
            entry.Coefficients[basis[i].Index] = solved[i];
            grouped[key] = entry;
        }
        foreach (var (factor, power, coefficients) in grouped.Values)
        {
            var polynomial = new RPoly(coefficients);
            if (!polynomial.IsZero) terms.Add(new(polynomial, factor, power));
        }
        terms = [.. terms.OrderBy(t => t.Factor.Degree).ThenBy(t => string.Join(",", t.Factor.Coefficients)).ThenBy(t => t.Power)];
        return true;
    }
}
