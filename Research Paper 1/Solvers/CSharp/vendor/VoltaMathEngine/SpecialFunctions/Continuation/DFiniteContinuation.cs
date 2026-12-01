using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Continuation;

/// <summary>
/// A linear ordinary differential equation Σ p_k(z) y^(k)(z) = 0 with polynomial coefficients that may be complex, so equations with non-rational
/// parameters (the hypergeometric equation at a = 0.3, say) can be continued. Each coefficient is stored as its ascending coefficients in z.
/// </summary>
internal sealed class LinearOde
{
    internal LinearOde(IEnumerable<Complex[]> coefficients)
    {
        var list = coefficients.Select(static c => TrimZeros(c)).ToList();
        while (list.Count > 0 && list[^1].Length == 0) list.RemoveAt(list.Count - 1);
        if (list.Count < 2) throw new ArgumentException("An equation needs a nonzero coefficient on some derivative of order 1 or more.");
        Coefficients = [.. list];
        var lead = Coefficients[^1];
        var roots = ComplexPolynomials.Roots(lead);
        var distinct = new List<Complex>();
        foreach (var root in roots)
            if (!distinct.Any(d => Complex.Abs(d - root) <= 1e-7 * Math.Max(1, Complex.Abs(root)))) distinct.Add(root);
        SingularPoints = [.. distinct];
    }

    internal Complex[][] Coefficients { get; }

    internal int Order => Coefficients.Length - 1;

    /// <summary>The roots of the coefficient of the highest derivative, each listed once. Every other point is an ordinary point.</summary>
    internal Complex[] SingularPoints { get; }

    private static Complex[] TrimZeros(Complex[] c)
    {
        var n = c.Length;
        while (n > 0 && c[n - 1] == Complex.Zero) n--;
        return c[..n];
    }

    /// <summary>The equation of a D-finite object already held with exact rational coefficients.</summary>
    internal static LinearOde FromOperator(DOperator op) =>
        new(op.C.Select(static p => p.Coefficients.Select(r => new Complex(ComplexPolynomials.ToDouble(r), 0)).ToArray()));

    /// <summary>Re-expands each coefficient about the point c, so that entry [k][j] multiplies (z - c)^j in the coefficient of y^(k).</summary>
    private Complex[][] Shifted(Complex c)
    {
        var shifted = new Complex[Coefficients.Length][];
        for (var k = 0; k < shifted.Length; k++)
        {
            var a = (Complex[])Coefficients[k].Clone();
            for (var i = 0; i < a.Length; i++)
                for (var j = a.Length - 2; j >= i; j--) a[j] += c * a[j + 1];
            shifted[k] = a;
        }
        return shifted;
    }

    /// <summary>
    /// Moves the state (y, y', ..., y^(r-1)) at the ordinary point <paramref name="c"/> to the point c + h by summing the Taylor series that the equation
    /// determines. The series is cut when its terms are below rounding for several terms in a row; the second result estimates the cut part.
    /// </summary>
    internal (Complex[] State, double Error, bool Converged) Step(Complex[] state, Complex c, Complex h)
    {
        var r = Order;
        var q = Shifted(c);
        var lead = q[r][0];
        var maxTerms = 4000;
        var u = new List<Complex>(maxTerms);
        var factorial = 1.0;
        for (var k = 0; k < r; k++)
        {
            if (k > 0) factorial *= k;
            u.Add(state[k] / factorial);
        }
        var result = new Complex[r];
        var power = Complex.One;
        var quiet = 0;
        var lastTerm = 0.0;
        var previousTerm = 0.0;
        for (var n = 0; n < maxTerms; n++)
        {
            // u[n + r] from the coefficient of t^n in the equation; u[0..r-1] come from the state.
            if (n + r >= u.Count)
            {
                var m = n;
                var sum = Complex.Zero;
                for (var k = 0; k <= r; k++)
                {
                    var poly = q[k];
                    var top = Math.Min(poly.Length - 1, m);
                    for (var j = 0; j <= top; j++)
                    {
                        if (k == r && j == 0) continue;
                        var index = m - j + k;
                        sum += poly[j] * Falling(index, k) * u[index];
                    }
                }
                u.Add(-sum / (lead * Falling(m + r, r)));
            }
            var termSize = 0.0;
            for (var k = 0; k < r; k++)
            {
                var term = Falling(n + k, k) * u[n + k] * power;
                result[k] += term;
                termSize = Math.Max(termSize, Complex.Abs(term));
            }
            var scale = result.Max(static v => Complex.Abs(v));
            previousTerm = lastTerm;
            lastTerm = termSize;
            if (termSize <= 1e-18 * Math.Max(scale, 1e-300)) quiet++; else quiet = 0;
            if (quiet >= 4 && n > r)
            {
                var ratio = previousTerm > 0 ? Math.Min(lastTerm / previousTerm, 0.9) : 0.5;
                return (result, lastTerm * (1 + ratio / (1 - ratio)) * 4 + 1e-16 * scale, true);
            }
            power *= h;
        }
        return (result, Math.Max(lastTerm, 1e-300) * 1e3, false);
    }

    /// <summary>n (n - 1) ... (n - k + 1), the factor that the k-th derivative puts on the n-th coefficient.</summary>
    private static double Falling(int n, int k)
    {
        var value = 1.0;
        for (var i = 0; i < k; i++) value *= n - i;
        return value;
    }
}

/// <summary>The transition matrix of a continuation, with how it was found.</summary>
/// <param name="Matrix">Maps the state (y, y', ...) at the start of the path to the state at its end; row i, column j.</param>
/// <param name="ErrorEstimate">An estimate of the size of the entries' error: the cut Taylor tails, carried to the end, plus rounding. It is not a bound.</param>
/// <param name="Steps">The number of Taylor steps.</param>
/// <param name="Refusal">A code when the continuation could not be done; the matrix is then null.</param>
internal sealed record DFiniteTransition(Complex[,]? Matrix, double ErrorEstimate, int Steps, string? Refusal, string? Detail)
{
    /// <summary>The label every value from this route carries: the errors are estimates, not enclosures.</summary>
    internal ApproximationStatus Status => Matrix is null ? ApproximationStatus.Unverified : ApproximationStatus.Estimate;

    /// <summary>The state after applying the matrix to <paramref name="start"/>.</summary>
    internal Complex[] Apply(IReadOnlyList<Complex> start)
    {
        var n = Matrix!.GetLength(0);
        var result = new Complex[n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) result[i] += Matrix[i, j] * start[j];
        return result;
    }
}

/// <summary>Continuation of solutions of a linear ODE with polynomial coefficients along a path that avoids its singular points.</summary>
internal static class DFiniteContinuation
{
    internal const int DefaultStepLimit = 400_000;

    /// <summary>The fraction of the distance to the nearest singular point that one step may cover. The series then converges at least like 2^-n.</summary>
    private const double StepFraction = 0.5;

    /// <summary>
    /// The matrix that carries the state (y, y', ..., y^(r-1)) at the start of the path to the state at its end, found by Taylor steps no longer than half the
    /// distance to the nearest singular point. A path that starts, ends or passes closer than rounding allows to a singular point gives
    /// <see cref="ContinuationCodes.NearSingularity"/>; too many steps give <see cref="ContinuationCodes.StepLimit"/>.
    /// </summary>
    internal static DFiniteTransition Transition(LinearOde ode, ContinuationPath path, int stepLimit = DefaultStepLimit)
    {
        var r = ode.Order;
        var states = new Complex[r][];
        for (var j = 0; j < r; j++)
        {
            states[j] = new Complex[r];
            states[j][j] = Complex.One;
        }
        var cursor = new PathCursor(path);
        var steps = 0;
        var errors = new List<double>();
        var errorSum = 0.0;
        var position = cursor.Position;
        while (!cursor.Done)
        {
            var distance = ode.SingularPoints.Length == 0 ? double.PositiveInfinity : ode.SingularPoints.Min(s => Complex.Abs(position - s));
            var scale = Math.Max(1, Complex.Abs(position));
            if (distance <= 1e-10 * scale)
                return new(null, 0, steps, ContinuationCodes.NearSingularity, $"The path comes within {distance:G3} of a singular point.");
            var allowed = StepFraction * (double.IsInfinity(distance) ? 1.0 : distance);
            var next = cursor.Propose(allowed);
            var h = next - position;
            if (steps++ >= stepLimit)
                return new(null, 0, steps, ContinuationCodes.StepLimit, $"More than {stepLimit} steps were needed.");
            var stepError = 0.0;
            for (var j = 0; j < r; j++)
            {
                var (state, error, converged) = ode.Step(states[j], position, h);
                if (!converged || !state.All(static v => Complex.IsFinite(v)))
                    return new(null, 0, steps, ContinuationCodes.NearSingularity, "The series for a step did not settle, which means the step reached a singularity of the equation.");
                states[j] = state;
                stepError = Math.Max(stepError, error);
            }
            errorSum += stepError;
            errors.Add(stepError);
            cursor.Commit();
            position = next;
        }
        var matrix = new Complex[r, r];
        var norm = 0.0;
        for (var i = 0; i < r; i++)
            for (var j = 0; j < r; j++)
            {
                matrix[i, j] = states[j][i];
                norm = Math.Max(norm, Complex.Abs(matrix[i, j]));
            }
        // Errors made early are carried through later steps, so the total is scaled by the growth of the matrix.
        var estimate = (errorSum + 1e-16 * steps) * Math.Max(1, norm);
        return new(matrix, estimate, steps, null, null);
    }

    /// <summary>The transition matrix around a loop based at <paramref name="basePoint"/> about <paramref name="point"/> (positive orientation), with the loop's radius.</summary>
    internal static DFiniteMonodromy Monodromy(LinearOde ode, Complex basePoint, Complex point)
    {
        var others = ode.SingularPoints.Where(s => Complex.Abs(s - point) > 1e-7 * Math.Max(1, Complex.Abs(point))).Select(s => Complex.Abs(s - point)).ToList();
        var radius = 0.4 * Math.Min(Complex.Abs(basePoint - point), others.Count == 0 ? double.PositiveInfinity : others.Min());
        var path = ContinuationPath.LoopAround(basePoint, point, radius);
        var transition = Transition(ode, path);
        if (transition.Matrix is null) return new(transition, radius, false);
        var r = ode.Order;
        var difference = 0.0;
        for (var i = 0; i < r; i++)
            for (var j = 0; j < r; j++) difference = Math.Max(difference, Complex.Abs(transition.Matrix[i, j] - (i == j ? Complex.One : Complex.Zero)));
        var norm = Enumerable.Range(0, r).SelectMany(i => Enumerable.Range(0, r).Select(j => Complex.Abs(transition.Matrix[i, j]))).Max();
        // Trivial monodromy: the matrix equals the identity within the error estimate, which marks an apparent singularity (or a point that is not one).
        var trivial = difference <= 1e-8 * Math.Max(1, norm) + 100 * transition.ErrorEstimate;
        return new(transition, radius, trivial);
    }

    /// <summary>
    /// The state of a D-finite object (an operator and its first derivatives at a rational ordinary point), carried along a path. The path must start at
    /// the object's base point.
    /// </summary>
    internal static (Complex[]? State, DFiniteTransition Transition) Continue(DFinite function, ContinuationPath path)
    {
        var ode = LinearOde.FromOperator(function.Operator);
        var transition = Transition(ode, path);
        if (transition.Matrix is null) return (null, transition);
        var initial = function.Initial.Select(static v => new Complex(ComplexPolynomials.ToDouble(v), 0)).ToArray();
        return (transition.Apply(initial), transition);
    }
}

/// <summary>The monodromy of a linear equation about one singular point.</summary>
/// <param name="Transition">The transition matrix around the loop.</param>
/// <param name="Radius">The radius of the small circle of the loop.</param>
/// <param name="IsTrivial">True when the matrix is the identity within its error estimate. For a singular point of the equation this marks it as apparent, with the estimate label.</param>
internal sealed record DFiniteMonodromy(DFiniteTransition Transition, double Radius, bool IsTrivial);
