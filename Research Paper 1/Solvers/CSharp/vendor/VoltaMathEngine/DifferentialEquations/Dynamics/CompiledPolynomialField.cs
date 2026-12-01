using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// Double-precision evaluation of a polynomial vector field whose parameters are supplied as numbers at call time. The components, their state
/// Jacobian and their parameter derivatives are differentiated exactly once and compiled into monomial tables, so the numerical routes
/// (continuation correctors, shooting integrations) do not rebuild dictionaries on every call.
/// </summary>
internal sealed class CompiledPolynomialField
{
    private readonly CompiledPolynomial[] _components;
    private readonly CompiledPolynomial[,] _jacobian;
    private readonly CompiledPolynomial[,] _parameterDerivatives;

    private CompiledPolynomialField(PolynomialVectorField field, IReadOnlyList<string> parameters)
    {
        Field = field;
        Parameters = [.. parameters];
        var symbols = field.Variables.Concat(parameters).ToArray();
        var n = field.Dimension;
        _components = [.. field.Components.Select(c => CompiledPolynomial.Compile(c, symbols))];
        var jacobian = field.Jacobian();
        _jacobian = new CompiledPolynomial[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) _jacobian[i, j] = CompiledPolynomial.Compile(jacobian[i, j], symbols);
        _parameterDerivatives = new CompiledPolynomial[n, parameters.Count];
        for (var i = 0; i < n; i++)
            for (var k = 0; k < parameters.Count; k++) _parameterDerivatives[i, k] = CompiledPolynomial.Compile(field.Components[i].Derivative(parameters[k]), symbols);
    }

    internal PolynomialVectorField Field { get; }
    internal string[] Parameters { get; }
    internal int Dimension => Field.Dimension;

    /// <summary>Compiles the field with the named parameters, or returns the refusal: a parameter that is a state variable, or a symbol left without a value.</summary>
    internal static CompiledPolynomialField? TryCompile(PolynomialVectorField field, IReadOnlyList<string> parameters, out string? refusal)
    {
        ArgumentNullException.ThrowIfNull(field);
        foreach (var p in parameters)
        {
            if (string.IsNullOrWhiteSpace(p)) { refusal = "every parameter must be named"; return null; }
            if (field.Variables.Contains(p, StringComparer.OrdinalIgnoreCase)) { refusal = $"{p} is a state variable, not a parameter"; return null; }
        }
        var unassigned = field.Parameters.Where(name => !parameters.Contains(name, StringComparer.OrdinalIgnoreCase)).ToList();
        if (unassigned.Count > 0) { refusal = $"every parameter other than {string.Join(", ", parameters)} must have a value; unsubstituted: {string.Join(", ", unassigned)}"; return null; }
        var resolved = parameters.Select(p => field.Parameters.FirstOrDefault(q => q.Equals(p, StringComparison.OrdinalIgnoreCase)) ?? p).ToList();
        refusal = null;
        return new CompiledPolynomialField(field, resolved);
    }

    internal double[] Values(double[] x, double[] parameters)
    {
        var point = Point(x, parameters);
        var values = new double[_components.Length];
        for (var i = 0; i < values.Length; i++) values[i] = _components[i].Evaluate(point);
        return values;
    }

    internal double[,] StateJacobian(double[] x, double[] parameters)
    {
        var point = Point(x, parameters);
        var n = Dimension;
        var values = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) values[i, j] = _jacobian[i, j].Evaluate(point);
        return values;
    }

    /// <summary>∂F/∂p_k for the k-th named parameter.</summary>
    internal double[] ParameterDerivative(double[] x, double[] parameters, int k)
    {
        var point = Point(x, parameters);
        var values = new double[Dimension];
        for (var i = 0; i < values.Length; i++) values[i] = _parameterDerivatives[i, k].Evaluate(point);
        return values;
    }

    private double[] Point(double[] x, double[] parameters)
    {
        var point = new double[Dimension + Parameters.Length];
        Array.Copy(x, point, Dimension);
        Array.Copy(parameters, 0, point, Dimension, Parameters.Length);
        return point;
    }

    /// <summary>A polynomial as parallel arrays of coefficients and exponent vectors over a fixed symbol order.</summary>
    private sealed class CompiledPolynomial(double[] coefficients, int[][] exponents)
    {
        internal static CompiledPolynomial Compile(SparsePolynomial polynomial, string[] symbols)
        {
            var coefficients = new List<double>();
            var exponents = new List<int[]>();
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                var powers = new int[symbols.Length];
                foreach (var (name, power) in monomial.Exponents)
                {
                    var index = Array.FindIndex(symbols, s => s.Equals(name, StringComparison.OrdinalIgnoreCase));
                    if (index < 0) throw new ArgumentException($"The symbol {name} has no value.");
                    powers[index] = power;
                }
                coefficients.Add(coefficient.ToDouble());
                exponents.Add(powers);
            }
            return new([.. coefficients], [.. exponents]);
        }

        internal double Evaluate(double[] point)
        {
            var total = 0.0;
            for (var t = 0; t < coefficients.Length; t++)
            {
                var term = coefficients[t];
                var powers = exponents[t];
                for (var s = 0; s < powers.Length; s++)
                    for (var k = 0; k < powers[s]; k++) term *= point[s];
                total += term;
            }
            return total;
        }
    }
}
