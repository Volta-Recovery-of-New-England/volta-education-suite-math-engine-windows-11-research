using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// An autonomous vector field (or a map) whose components are exact polynomials in the state variables. Any other symbol in a component is a
/// parameter. Derivatives are taken symbolically on the polynomials, never by finite differences.
/// </summary>
internal sealed class PolynomialVectorField
{
    internal PolynomialVectorField(IEnumerable<string> variables, IEnumerable<SparsePolynomial> components)
    {
        Variables = [.. variables];
        Components = [.. components];
        if (Variables.Length == 0 || Variables.Length != Components.Length) throw new ArgumentException("A vector field needs one component per state variable.");
    }

    internal ImmutableArray<string> Variables { get; }
    internal ImmutableArray<SparsePolynomial> Components { get; }
    internal int Dimension => Variables.Length;

    internal static bool TryParse(IReadOnlyList<string> variables, IReadOnlyList<string> components, out PolynomialVectorField? field, out string? diagnostic)
    {
        field = null;
        if (variables.Count == 0 || variables.Count != components.Count) { diagnostic = "one component per state variable is required"; return false; }
        var polynomials = new List<SparsePolynomial>();
        foreach (var text in components)
        {
            if (!TryParsePolynomial(text, out var polynomial)) { diagnostic = $"component '{text}' is not an exact polynomial"; return false; }
            polynomials.Add(polynomial);
        }
        field = new PolynomialVectorField(variables, polynomials);
        diagnostic = null;
        return true;
    }

    internal static PolynomialVectorField Parse(IReadOnlyList<string> variables, params string[] components) =>
        TryParse(variables, components, out var field, out var diagnostic) ? field! : throw new ArgumentException(diagnostic);

    internal static bool TryParsePolynomial(string text, out SparsePolynomial polynomial)
    {
        polynomial = SparsePolynomial.Zero;
        var parsed = new MathExpressionParser().Parse(text).Expression;
        return parsed is not null && SparsePolynomial.TryFromExpression(parsed, out polynomial);
    }

    internal static SparsePolynomial ParsePolynomial(string text) =>
        TryParsePolynomial(text, out var polynomial) ? polynomial : throw new ArgumentException($"'{text}' is not an exact polynomial.");

    internal static SparsePolynomial Constant(Rational value) => value == Rational.Zero ? SparsePolynomial.Zero : SparsePolynomial.FromTerm(new PolynomialMonomial(), value);

    internal static SparsePolynomial Variable(string name) => SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [name] = 1 }), Rational.One);

    /// <summary>The parameters: every symbol in a component that is not a state variable.</summary>
    internal ImmutableArray<string> Parameters =>
        [.. Components.SelectMany(static c => c.Terms.Keys.SelectMany(static m => m.Exponents.Keys))
            .Where(name => !Variables.Contains(name, StringComparer.OrdinalIgnoreCase))
            .Distinct(StringComparer.OrdinalIgnoreCase)
            .Order(StringComparer.OrdinalIgnoreCase)];

    internal SparsePolynomial[,] Jacobian()
    {
        var n = Dimension;
        var jacobian = new SparsePolynomial[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                jacobian[i, j] = Components[i].Derivative(Variables[j]);
        return jacobian;
    }

    internal SparsePolynomial Divergence()
    {
        var sum = SparsePolynomial.Zero;
        for (var i = 0; i < Dimension; i++) sum = sum.Add(Components[i].Derivative(Variables[i]));
        return sum;
    }

    /// <summary>The Lie derivative grad(v) . F, computed exactly.</summary>
    internal SparsePolynomial LieDerivative(SparsePolynomial v)
    {
        var sum = SparsePolynomial.Zero;
        for (var i = 0; i < Dimension; i++) sum = sum.Add(v.Derivative(Variables[i]).Multiply(Components[i]));
        return sum;
    }

    /// <summary>Substitutes exact values for named symbols (parameters or state variables) in every component.</summary>
    internal PolynomialVectorField WithValues(IReadOnlyDictionary<string, Rational> values) =>
        new(Variables, Components.Select(c => Substitute(c, values)));

    /// <summary>Moves the given point to the origin: x is replaced by x + point.</summary>
    internal PolynomialVectorField TranslatedTo(IReadOnlyList<Rational> point)
    {
        if (point.Count != Dimension) throw new ArgumentException("The point must have one coordinate per state variable.");
        return new(Variables, Components.Select(c => Shift(c, point)));
    }

    internal SparsePolynomial Shift(SparsePolynomial polynomial, IReadOnlyList<Rational> point)
    {
        var shifted = polynomial;
        for (var i = 0; i < Dimension; i++)
            if (point[i] != Rational.Zero) shifted = shifted.Compose(Variables[i], Variable(Variables[i]).Add(Constant(point[i])));
        return shifted;
    }

    internal static SparsePolynomial Substitute(SparsePolynomial polynomial, IReadOnlyDictionary<string, Rational> values)
    {
        var result = polynomial;
        foreach (var (name, value) in values) result = result.Compose(name, Constant(value));
        return result;
    }

    /// <summary>Exact value of a polynomial at a point, or null when a symbol in it has no value.</summary>
    internal static Rational? Evaluate(SparsePolynomial polynomial, IReadOnlyDictionary<string, Rational> point)
    {
        var total = Rational.Zero;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var term = coefficient;
            foreach (var (name, power) in monomial.Exponents)
            {
                if (!TryLookup(point, name, out var value)) return null;
                for (var k = 0; k < power; k++) term *= value;
            }
            total += term;
        }
        return total;
    }

    internal static double EvaluateDouble(SparsePolynomial polynomial, IReadOnlyDictionary<string, double> point)
    {
        var total = 0.0;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var term = coefficient.ToDouble();
            foreach (var (name, power) in monomial.Exponents)
            {
                var value = point.TryGetValue(name, out var v) ? v
                    : point.FirstOrDefault(pair => string.Equals(pair.Key, name, StringComparison.OrdinalIgnoreCase)) is { Key: not null } found ? found.Value
                    : double.NaN;
                term *= Math.Pow(value, power);
            }
            total += term;
        }
        return total;
    }

    internal Dictionary<string, Rational> Point(IReadOnlyList<Rational> state)
    {
        var point = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < Dimension; i++) point[Variables[i]] = state[i];
        return point;
    }

    internal Rational[]? EvaluateAt(IReadOnlyList<Rational> state)
    {
        var point = Point(state);
        var values = new Rational[Dimension];
        for (var i = 0; i < Dimension; i++)
        {
            if (Evaluate(Components[i], point) is not { } value) return null;
            values[i] = value;
        }
        return values;
    }

    /// <summary>The exact Jacobian at a rational point, or null when a parameter is left without a value.</summary>
    internal ExactMatrix? JacobianAt(IReadOnlyList<Rational> state)
    {
        var point = Point(state);
        var jacobian = Jacobian();
        var entries = new List<Rational>();
        for (var i = 0; i < Dimension; i++)
            for (var j = 0; j < Dimension; j++)
            {
                if (Evaluate(jacobian[i, j], point) is not { } value) return null;
                entries.Add(value);
            }
        return new ExactMatrix(Dimension, Dimension, entries);
    }

    /// <summary>A double-precision right-hand side for the numerical integrators. Parameters must already be substituted.</summary>
    internal Func<double[], double[]> CompileDouble()
    {
        var variables = Variables;
        var components = Components;
        return state =>
        {
            var point = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase);
            for (var i = 0; i < variables.Length; i++) point[variables[i]] = state[i];
            var values = new double[components.Length];
            for (var i = 0; i < components.Length; i++) values[i] = EvaluateDouble(components[i], point);
            return values;
        };
    }

    /// <summary>A double-precision Jacobian for variational equations and Lyapunov-exponent frames.</summary>
    internal Func<double[], double[,]> CompileJacobianDouble()
    {
        var variables = Variables;
        var jacobian = Jacobian();
        var n = Dimension;
        return state =>
        {
            var point = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase);
            for (var i = 0; i < n; i++) point[variables[i]] = state[i];
            var values = new double[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    values[i, j] = EvaluateDouble(jacobian[i, j], point);
            return values;
        };
    }

    private static bool TryLookup(IReadOnlyDictionary<string, Rational> point, string name, out Rational value)
    {
        if (point.TryGetValue(name, out value)) return true;
        foreach (var (key, candidate) in point)
            if (string.Equals(key, name, StringComparison.OrdinalIgnoreCase)) { value = candidate; return true; }
        value = Rational.Zero;
        return false;
    }

    internal static ExpressionNode Render(SparsePolynomial polynomial) => polynomial.ToExpression();
}
