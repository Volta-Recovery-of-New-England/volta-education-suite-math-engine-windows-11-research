using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DifferentialEquations.OdeOperations;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Linear systems y' = A y with a constant rational matrix: the exact matrix exponential, the general and initial-value solutions, and a phase-portrait
/// object that keeps the state order. The exponential is exact when the spectrum is rational (Putzer's recursion with exact integration) and for
/// 2 by 2 matrices with any real or complex spectrum; larger matrices with irrational or complex eigenvalues are refused.
/// </summary>
internal static class MatrixSystems
{
    internal const string MatrixExponential = "ode-matrix-exponential";
    internal const string LinearSystem = "ode-linear-system";
    internal const string PhasePortrait = "ode-phase-portrait";
    private const int MaximumSize = 6;

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (MatrixExponential, "Exact matrix exponential exp(A t) of a rational matrix: rational spectrum of any size up to 6, or any 2 by 2 matrix", (e, _) => EvaluateExponential(e)),
        (LinearSystem, "General solution (constants C1..Cn) or initial-value solution of y' = A y for a rational matrix A", (e, _) => EvaluateSystem(e)),
        (PhasePortrait, "Phase object of a first-order system: ordered states, vector field, equilibria and, for linear planar systems, the portrait type", (e, _) => EvaluatePhase(e))
    ];

    private static SymbolicResult Fail(string message, string operation) => SymbolicResult.Failed(message, operation);

    private static bool TryMatrix(ExpressionNode node, out Rational[][] rows, out string reason)
    {
        rows = [];
        reason = "";
        if (node is not MatrixExpression m) { reason = "The first argument must be a matrix object."; return false; }
        if (m.Rows != m.Columns) { reason = "The system matrix must be square."; return false; }
        if (m.Rows > MaximumSize) { reason = $"Matrices larger than {MaximumSize} by {MaximumSize} are outside the supported range."; return false; }
        rows = new Rational[m.Rows][];
        for (var i = 0; i < m.Rows; i++)
        {
            rows[i] = new Rational[m.Columns];
            for (var j = 0; j < m.Columns; j++)
            {
                if (!Ex.TryRational(Simplify(m[i, j]), out rows[i][j])) { reason = "Every matrix entry must be a rational number."; return false; }
            }
        }
        return true;
    }

    private static Rational[][] Multiply(Rational[][] a, Rational[][] b)
    {
        var n = a.Length;
        var result = new Rational[n][];
        for (var i = 0; i < n; i++)
        {
            result[i] = new Rational[n];
            for (var j = 0; j < n; j++)
            {
                var sum = Rational.Zero;
                for (var k = 0; k < n; k++) sum += a[i][k] * b[k][j];
                result[i][j] = sum;
            }
        }
        return result;
    }

    private static Rational[][] Identity(int n) => Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => i == j ? Rational.One : Rational.Zero).ToArray()).ToArray();

    /// <summary>Characteristic polynomial coefficients (lowest degree first, monic) by the Faddeev-LeVerrier recursion.</summary>
    private static RPoly CharacteristicPolynomial(Rational[][] a)
    {
        var n = a.Length;
        var coefficients = new Rational[n + 1];
        coefficients[n] = Rational.One;
        var m = Identity(n);
        for (var k = 1; k <= n; k++)
        {
            var am = Multiply(a, m);
            var trace = Rational.Zero;
            for (var i = 0; i < n; i++) trace += am[i][i];
            var c = -trace / new Rational(k, 1);
            coefficients[n - k] = c;
            m = am;
            for (var i = 0; i < n; i++) m[i][i] += c;
        }
        return new RPoly(coefficients);
    }

    // ---- terms c * t^p * exp(mu t) ----------------------------------------------------------------------------------------------------

    private sealed class Terms
    {
        internal Dictionary<(int P, Rational Mu), Rational> Map { get; } = [];

        internal void Add(int p, Rational mu, Rational coefficient)
        {
            if (coefficient == Rational.Zero) return;
            var key = (p, mu);
            var sum = (Map.TryGetValue(key, out var current) ? current : Rational.Zero) + coefficient;
            if (sum == Rational.Zero) Map.Remove(key); else Map[key] = sum;
        }

        internal Terms Scaled(Rational factor)
        {
            var result = new Terms();
            foreach (var ((p, mu), c) in Map) result.Add(p, mu, c * factor);
            return result;
        }

        internal Terms Plus(Terms other)
        {
            var result = new Terms();
            foreach (var ((p, mu), c) in Map) result.Add(p, mu, c);
            foreach (var ((p, mu), c) in other.Map) result.Add(p, mu, c);
            return result;
        }

        internal Terms Derivative()
        {
            var result = new Terms();
            foreach (var ((p, mu), c) in Map)
            {
                if (p > 0) result.Add(p - 1, mu, c * new Rational(p, 1));
                result.Add(p, mu, c * mu);
            }
            return result;
        }

        internal Rational ValueAtZero() => Map.Where(static kv => kv.Key.P == 0).Aggregate(Rational.Zero, static (s, kv) => s + kv.Value);

        internal bool SameAs(Terms other) => Map.Count == other.Map.Count && Map.All(kv => other.Map.TryGetValue(kv.Key, out var v) && v == kv.Value);

        /// <summary>The convolution r(t) = integral from 0 to t of exp(lambda (t - s)) times this(s) ds, computed term by term in closed form.</summary>
        internal Terms ConvolveWithExponential(Rational lambda)
        {
            var result = new Terms();
            foreach (var ((p, mu), c) in Map)
            {
                if (mu == lambda)
                {
                    result.Add(p + 1, lambda, c / new Rational(p + 1, 1));
                    continue;
                }
                var kappa = mu - lambda;
                // integral of s^p exp(kappa s) from 0 to t = exp(kappa t) sum_j (-1)^j p!/(p-j)! t^(p-j)/kappa^(j+1) - (-1)^p p!/kappa^(p+1)
                var falling = Rational.One;
                var power = Rational.One;
                for (var j = 0; j <= p; j++)
                {
                    power *= kappa;
                    if (j > 0) falling *= new Rational(p - j + 1, 1);
                    var sign = j % 2 == 0 ? Rational.One : -Rational.One;
                    result.Add(p - j, mu, c * sign * falling / power);
                }
                var factorial = Rational.One;
                for (var j = 2; j <= p; j++) factorial *= new Rational(j, 1);
                var constantSign = p % 2 == 0 ? Rational.One : -Rational.One;
                result.Add(0, lambda, -c * constantSign * factorial / power);
            }
            return result;
        }

        internal ExpressionNode ToExpression(ExpressionNode t)
        {
            ExpressionNode? total = null;
            foreach (var ((p, mu), c) in Map.OrderBy(static kv => kv.Key.Mu).ThenBy(static kv => kv.Key.P))
            {
                var magnitude = c < Rational.Zero ? -c : c;
                ExpressionNode? rest = null;
                if (p > 0) rest = p == 1 ? t : Ex.Pow(t, Ex.Int(p));
                if (mu != Rational.Zero) { var e = Ex.Fn("exp", Ex.Mul(Ex.Rat(mu), t)); rest = rest is null ? e : Ex.Mul(rest, e); }
                ExpressionNode term;
                if (rest is null) term = Ex.Rat(magnitude);
                else
                {
                    var top = magnitude.Numerator.IsOne ? rest : Ex.Mul(Ex.Rat(new Rational(magnitude.Numerator, System.Numerics.BigInteger.One)), rest);
                    term = magnitude.Denominator.IsOne ? top : Ex.Div(top, Ex.Rat(new Rational(magnitude.Denominator, System.Numerics.BigInteger.One)));
                }
                total = total is null ? c < Rational.Zero ? Ex.Neg(term) : term : c < Rational.Zero ? Ex.Sub(total, term) : Ex.Add(total, term);
            }
            return total ?? Ex.Int(0);
        }
    }

    // ---- the exponential --------------------------------------------------------------------------------------------------------------

    private enum Route { Rational, Planar }

    /// <summary>The exponential as a matrix of expressions in <paramref name="t"/>, with a note describing how it was verified. Null with a reason when unsupported.</summary>
    private static ExpressionNode[][]? Exponential(Rational[][] a, ExpressionNode t, out string rule, out string reason)
    {
        rule = "";
        reason = "";
        var n = a.Length;
        var polynomial = CharacteristicPolynomial(a);
        var factorization = PolynomialFactoring.Factor(polynomial);
        var rationalSpectrum = factorization.Unfactored.Length == 0 && factorization.Factors.All(static f => f.Poly.Degree == 1);
        if (rationalSpectrum)
        {
            var eigenvalues = factorization.Factors.SelectMany(static f => Enumerable.Repeat(-f.Poly[0], f.Multiplicity)).ToArray();
            var terms = new List<Terms>();
            var first = new Terms();
            first.Add(0, eigenvalues[0], Rational.One);
            terms.Add(first);
            for (var k = 1; k < n; k++) terms.Add(terms[k - 1].ConvolveWithExponential(eigenvalues[k]));
            var e = new Terms[n][];
            for (var i = 0; i < n; i++) e[i] = Enumerable.Range(0, n).Select(static _ => new Terms()).ToArray();
            var p = Identity(n);
            for (var k = 0; k < n; k++)
            {
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++) e[i][j] = e[i][j].Plus(terms[k].Scaled(p[i][j]));
                var shifted = a.Select(static r => r.ToArray()).ToArray();
                for (var i = 0; i < n; i++) shifted[i][i] -= eigenvalues[k];
                p = Multiply(shifted, p);
            }
            // exact check: E(0) = I and E' = A E, entry by entry in the term representation
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    if (e[i][j].ValueAtZero() != (i == j ? Rational.One : Rational.Zero)) { reason = "The computed exponential failed its initial condition, so it was not returned."; return null; }
                    var rhs = new Terms();
                    for (var k = 0; k < n; k++) rhs = rhs.Plus(e[k][j].Scaled(a[i][k]));
                    if (!e[i][j].Derivative().SameAs(rhs)) { reason = "The computed exponential failed the differential identity E' = A E, so it was not returned."; return null; }
                }
            rule = "putzer-recursion-with-exact-integration-checked-exactly-the-derivative-of-E-is-A-E-and-E-at-zero-is-the-identity";
            return e.Select(row => row.Select(x => x.ToExpression(t)).ToArray()).ToArray();
        }
        if (n != 2) return BasisExponential(a, t, polynomial, out rule, out reason);
        // planar: e^{At} = e^{a t} (C(t) I + S(t) B) with a = tr/2, B = A - a I, d = det B
        var half = (a[0][0] + a[1][1]) / new Rational(2, 1);
        var b = new[] { new[] { a[0][0] - half, a[0][1] }, new[] { a[1][0], a[1][1] - half } };
        var q = b[0][0] * b[1][1] - b[0][1] * b[1][0]; // det B = -(B squared) scalar: B^2 = -q I
        ExpressionNode c, s;
        string kind;
        if (q > Rational.Zero)
        {
            var (w, reciprocalOverRoot) = RootForm(q);
            c = Ex.Fn("cos", Ex.Mul(w, t));
            s = Ex.Mul(reciprocalOverRoot, Ex.Fn("sin", Ex.Mul(w, t)));
            kind = "complex-eigenvalues-cos-sin";
        }
        else if (q < Rational.Zero)
        {
            var (w, reciprocalOverRoot) = RootForm(-q);
            c = Ex.Fn("cosh", Ex.Mul(w, t));
            s = Ex.Mul(reciprocalOverRoot, Ex.Fn("sinh", Ex.Mul(w, t)));
            kind = "irrational-real-eigenvalues-hyperbolic-pair";
        }
        else
        {
            c = Ex.Int(1);
            s = t;
            kind = "repeated-eigenvalue-nilpotent-part";
        }
        var envelope = half == Rational.Zero ? null : Ex.Fn("exp", Ex.Mul(Ex.Rat(half), t));
        var result = new ExpressionNode[2][];
        for (var i = 0; i < 2; i++)
        {
            result[i] = new ExpressionNode[2];
            for (var j = 0; j < 2; j++)
            {
                var inner = Ex.Add(i == j ? c : Ex.Int(0), Ex.Mul(Ex.Rat(b[i][j]), s));
                var entry = OdeTermCollector.Ordered(Simplify(inner));
                result[i][j] = envelope is null ? entry : Ex.Mul(envelope, entry);
            }
        }
        if (!NumericCheck(a, result, t is SymbolExpression ts ? ts.Name : "t", out reason)) return null;
        rule = $"planar-closed-form-{kind}-checked-numerically-the-derivative-of-E-is-A-E";
        return result;
    }

    /// <summary>Entry-by-entry numerical check of E(0) = I and E' = A E on a closed form.</summary>
    private static bool NumericCheck(Rational[][] a, ExpressionNode[][] result, string tSymbol, out string reason)
    {
        reason = "";
        var n = a.Length;
        var compiled = new Func<double, double>[n][];
        for (var i = 0; i < n; i++)
        {
            compiled[i] = new Func<double, double>[n];
            for (var j = 0; j < n; j++)
            {
                if (!DoubleFunctionBridge.TryCompile(result[i][j], tSymbol, out var f)) { reason = "The closed form could not be evaluated for verification."; return false; }
                compiled[i][j] = f;
            }
        }
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                if (Math.Abs(compiled[i][j](0) - (i == j ? 1 : 0)) > 1e-12) { reason = "The closed form failed its initial condition, so it was not returned."; return false; }
                foreach (var point in new[] { 0.2, 0.7, 1.3 })
                {
                    const double h = 1e-5;
                    var derivative = (compiled[i][j](point + h) - compiled[i][j](point - h)) / (2 * h);
                    var rhs = 0.0;
                    for (var k = 0; k < n; k++) rhs += ExactMatrix.ToDouble(a[i][k]) * compiled[k][j](point);
                    if (Math.Abs(derivative - rhs) > 1e-6 * Math.Max(1, Math.Abs(rhs))) { reason = "The closed form failed the differential identity E' = A E, so it was not returned."; return false; }
                }
            }
        return true;
    }

    /// <summary>
    /// For a matrix of any size whose characteristic polynomial splits over the rationals into linear and quadratic factors: e^(At) is the sum over k of phi_k(t) A^k, where each phi_k is
    /// a combination of the solution basis of the characteristic equation with phi_k^(d)(0) = 1 when d = k and 0 otherwise, so complex pairs give cosines and sines.
    /// </summary>
    private static ExpressionNode[][]? BasisExponential(Rational[][] a, ExpressionNode t, RPoly polynomial, out string rule, out string reason)
    {
        rule = "";
        var n = a.Length;
        var tName = t is SymbolExpression ts ? ts.Name : "t";
        var basis = HigherOrderSolvers.NthBasis(polynomial, tName, out _, out var basisReason);
        if (basis is null || basis.Count != n)
        {
            reason = "Matrices larger than 2 by 2 are supported only when the characteristic polynomial splits into linear and quadratic factors over the rationals. " + (basisReason ?? "");
            reason = reason.TrimEnd();
            return null;
        }
        var zero = Ex.Int(0);
        var w = new Rational[n, n];
        for (var j = 0; j < n; j++)
        {
            var derivative = basis[j];
            for (var d = 0; d < n; d++)
            {
                var value = OdeOperations.Simplify(Ex.Substitute(derivative, tName, zero));
                if (!Ex.TryRational(value, out w[d, j])) { reason = "The characteristic roots are irrational, so the matrix exponential is not located exactly. No solution is claimed."; return null; }
                var next = OdeOperations.Diff(derivative, tName);
                if (next is null) { reason = "The solution basis could not be differentiated."; return null; }
                derivative = OdeOperations.Simplify(next);
            }
        }
        var powers = new List<Rational[][]> { Identity(n) };
        for (var k = 1; k < n; k++) powers.Add(Multiply(a, powers[k - 1]));
        var coefficients = new Rational[n][];
        for (var k = 0; k < n; k++)
        {
            var rhs = Enumerable.Range(0, n).Select(d => d == k ? Rational.One : Rational.Zero).ToArray();
            if (!RationalLinearSystem.TrySolve(w, rhs, out coefficients[k])) { reason = "The solution basis is not independent at zero, so no solution is claimed."; return null; }
        }
        var result = new ExpressionNode[n][];
        for (var i = 0; i < n; i++)
        {
            result[i] = new ExpressionNode[n];
            for (var l = 0; l < n; l++)
            {
                ExpressionNode? total = null;
                for (var j = 0; j < n; j++)
                {
                    var c = Rational.Zero;
                    for (var k = 0; k < n; k++) c += coefficients[k][j] * powers[k][i][l];
                    if (c == Rational.Zero) continue;
                    var term = Ex.Mul(Ex.Rat(c), basis[j]);
                    total = total is null ? term : Ex.Add(total, term);
                }
                result[i][l] = total is null ? zero : OdeTermCollector.Ordered(OdeOperations.Simplify(total));
            }
        }
        if (!NumericCheck(a, result, tName, out reason)) return null;
        rule = "characteristic-solution-basis-checked-numerically-the-derivative-of-E-is-A-E";
        return result;
    }

    /// <summary>
    /// The square root of a positive rational in lowest terms, k sqrt(m) with m square-free (a plain rational when it is a perfect square), and 1 / that root with the radical rationalised:
    /// sqrt(33/4) is sqrt(33)/2 and its reciprocal is 2 sqrt(33)/33.
    /// </summary>
    private static (ExpressionNode Root, ExpressionNode Reciprocal) RootForm(Rational value)
    {
        var product = value.Numerator * value.Denominator;
        System.Numerics.BigInteger outside = 1, inside = product;
        for (System.Numerics.BigInteger f = 2; f * f <= inside; f += 1)
            while (inside % (f * f) == 0) { inside /= f * f; outside *= f; }
        var coefficient = new Rational(outside, value.Denominator);
        if (inside.IsOne) return (Ex.Rat(coefficient), Ex.Rat(Rational.One / coefficient));
        var radical = Ex.Fn("sqrt", Ex.Rat(new Rational(inside, System.Numerics.BigInteger.One)));
        var root = coefficient == Rational.One ? radical : Ex.Mul(Ex.Rat(coefficient), radical);
        return (root, Ex.Mul(Ex.Rat(Rational.One / (coefficient * new Rational(inside, System.Numerics.BigInteger.One))), radical));
    }

    private static class DoubleFunctionBridge
    {
        internal static bool TryCompile(ExpressionNode e, string variable, out Func<double, double> f) => DoubleFunction.TryCompile(e, variable, out f, out _);
    }

    private static SymbolicResult EvaluateExponential(ExpressionNode expression)
    {
        if (!TryCall(expression, "odematexp", MatrixExponential, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not (SymbolExpression or LiteralExpression) || call.Arguments[1] is not { } t) return Fail("The second argument must be the time variable name, or a number for e^A.", MatrixExponential);
        if (!TryMatrix(call.Arguments[0], out var a, out var reason)) return Fail(reason, MatrixExponential);
        // For a number in place of the time, the closed form is found in t and then evaluated there, so e^A is e^(A t) at t = 1.
        var e = Exponential(a, t is SymbolExpression ? t : new SymbolExpression("t"), out var rule, out reason);
        if (e is null) return Fail(reason, MatrixExponential);
        if (t is not SymbolExpression)
        {
            var at = new[] { new KeyValuePair<string, ExpressionNode>("t", t) };
            var evaluated = e.Select(row => row.Select(entry => SubstitutionService.Apply(entry, at) is { IsSuccess: true, Expression: { } value } ? Simplify(value) : entry).ToArray()).ToArray();
            e = evaluated;
        }
        return SymbolicResult.Evaluated(new MatrixExpression(a.Length, a.Length, e.SelectMany(static r => r)), MatrixExponential) with { Rules = [rule] };
    }

    // ---- solutions --------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateSystem(ExpressionNode expression)
    {
        if (!TryCall(expression, "odesystem", LinearSystem, 2, 4, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 3) return Fail("Initial values need the starting time and the state: odesystem(A, t, t0, vector(y0)).", LinearSystem);
        if (args[1] is not SymbolExpression t) return Fail("The second argument must be the time variable name.", LinearSystem);
        if (!TryMatrix(args[0], out var a, out var reason)) return Fail(reason, LinearSystem);
        var n = a.Length;
        var e = Exponential(a, t, out var rule, out reason);
        if (e is null) return Fail(reason, LinearSystem);
        ExpressionNode[] constants;
        ExpressionNode[][] fundamental = e;
        var rules = new List<string> { rule };
        if (args.Length == 2)
        {
            constants = Enumerable.Range(1, n).Select(static i => (ExpressionNode)Ex.Sym("C" + i)).ToArray();
            rules.Add("general-solution-is-the-matrix-exponential-times-a-vector-of-constants");
        }
        else
        {
            if (args[3] is not FunctionExpression { Name: "vector" } y0 || y0.Arguments.Length != n) return Fail($"The initial state must be vector(...) with {n} entries, one per state.", LinearSystem);
            constants = [.. y0.Arguments];
            var shift = Simplify(Ex.Sub(t, args[2]));
            if (Ex.FreeSymbols(args[2]).Contains(t.Name)) return Fail("The starting time must not depend on the time variable.", LinearSystem);
            fundamental = e.Select(row => row.Select(x => Simplify(Ex.Substitute(x, t.Name, shift))).ToArray()).ToArray();
            rules.Add("initial-value-solution-is-exp-of-A-times-t-minus-t0-applied-to-the-initial-state");
        }
        var components = new ExpressionNode[n];
        for (var i = 0; i < n; i++)
        {
            ExpressionNode? sum = null;
            for (var j = 0; j < n; j++)
            {
                if (Ex.IsZero(Simplify(fundamental[i][j])) || Ex.IsZero(Simplify(constants[j]))) continue;
                var term = Ex.Mul(fundamental[i][j], constants[j]);
                sum = sum is null ? term : Ex.Add(sum, term);
            }
            components[i] = Simplify(sum ?? Ex.Int(0));
        }
        return SymbolicResult.Evaluated(Ex.Fn("vector", components), LinearSystem) with { Rules = [.. rules] };
    }

    // ---- phase object -----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluatePhase(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "odephase", Arguments.Length: 2 } call
            || call.Arguments[0] is not FunctionExpression { Name: "vector" } field || call.Arguments[1] is not FunctionExpression { Name: "vector" } list
            || list.Arguments.Any(static a => a is not SymbolExpression))
            return Fail("Use odephase(vector(f1, f2, ...), vector(s1, s2, ...)) with one right-hand side per named state.", PhasePortrait);
        if (field.Arguments.Length != list.Arguments.Length) return Fail("There must be exactly one right-hand side per state.", PhasePortrait);
        var states = list.Arguments.Cast<SymbolExpression>().Select(static s => s.Name).ToArray();
        if (states.Distinct(StringComparer.Ordinal).Count() != states.Length) return Fail("The state names must be distinct.", PhasePortrait);
        var n = states.Length;
        var rules = new List<string> { "state-order-is-preserved-as-given" };
        var jacobian = new Rational[n][];
        var offset = new Rational[n];
        var affine = true;
        for (var i = 0; i < n && affine; i++)
        {
            jacobian[i] = new Rational[n];
            for (var j = 0; j < n && affine; j++)
            {
                var d = Diff(field.Arguments[i], states[j]);
                if (d is null || !Ex.TryRational(Simplify(d), out jacobian[i][j])) affine = false;
            }
            if (!affine) break;
            var zero = Simplify(SymbolicEngine.Substitute(field.Arguments[i], states.ToDictionary(static s => s, static _ => (ExpressionNode)Ex.Int(0), StringComparer.Ordinal)));
            if (!Ex.TryRational(zero, out offset[i])) affine = false;
        }
        ExpressionNode equilibria, classification;
        if (!affine)
        {
            equilibria = Ex.Sym("unknown");
            classification = Ex.Sym("nonlinear_not_classified");
            rules.Add("the-field-is-not-affine-with-rational-coefficients-so-equilibria-and-type-are-not-computed-here");
        }
        else
        {
            var matrix = new ExactMatrix(n, n, jacobian.SelectMany(static r => r));
            var solution = matrix.Solve([.. offset.Select(static v => -v)]);
            if (solution.Kind == SolutionKind.Inconsistent) equilibria = Ex.Sym("none");
            else if (solution.FreeBasis.Length > 0) equilibria = Ex.Sym("line_of_equilibria");
            else equilibria = Ex.Fn("vector", Ex.Fn("vector", solution.Particular.Select(static v => (ExpressionNode)Ex.Rat(v)).ToArray()));
            rules.Add("affine-field-equilibria-from-an-exact-linear-solve");
            if (n == 2)
            {
                var tr = jacobian[0][0] + jacobian[1][1];
                var det = jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0];
                var disc = tr * tr - new Rational(4, 1) * det;
                string kind;
                if (det < Rational.Zero) kind = "saddle";
                else if (det == Rational.Zero) kind = "degenerate-zero-eigenvalue";
                else if (tr == Rational.Zero) kind = "center";
                else if (disc < Rational.Zero) kind = tr < Rational.Zero ? "stable-spiral" : "unstable-spiral";
                else if (disc == Rational.Zero) kind = tr < Rational.Zero ? "stable-degenerate-node" : "unstable-degenerate-node";
                else kind = tr < Rational.Zero ? "stable-node" : "unstable-node";
                classification = Ex.Sym(kind.Replace('-', '_'));
                rules.Add("planar-type-from-trace-determinant-and-discriminant");
            }
            else
            {
                classification = Ex.Sym("linear_not_classified_beyond_two_states");
                rules.Add("portrait-type-is-given-only-for-two-states");
            }
        }
        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Fn("vector", [.. list.Arguments]), Ex.Fn("vector", [.. field.Arguments]), equilibria, classification), PhasePortrait) with { Rules = [.. rules] };
    }
}
