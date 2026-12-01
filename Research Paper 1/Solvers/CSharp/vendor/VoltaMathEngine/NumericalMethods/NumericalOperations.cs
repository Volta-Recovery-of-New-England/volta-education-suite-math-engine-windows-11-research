using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// The calculator-facing numerical operations. Each takes the whole call as its operand, returns a number or a vector, and
/// refuses with the method's own diagnostic when the run did not converge, rather than returning an unqualified value.
/// </summary>
public static class NumericalOperations
{
    public const string Root = "numerical-root";
    public const string Integral = "numerical-integral";
    public const string Derivative = "numerical-derivative";
    public const string Minimum = "numerical-minimum";
    public const string Interpolation = "numerical-interpolation";
    public const string LinearProgramMaximum = "linear-program-maximum";
    public const string LinearProgramMinimum = "linear-program-minimum";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Root, "Numerical root of f(x) between two bracketing values (Brent's method)", (e, _) => Run(e, "nroot", Root, 4, args => OnFunction(args, Root, (f, a, b) => Report(RootFinders.Brent(f, a, b, NumericalSettings.Active.Tolerance, NumericalSettings.Active.Budget), Root)))),
        (Integral, "Numerical definite integral by adaptive Simpson quadrature", (e, _) => Run(e, "nintegral", Integral, 4, args => OnFunction(args, Integral, (f, a, b) => Report(Quadrature.AdaptiveSimpson(f, a, b, NumericalSettings.Active.Tolerance, NumericalSettings.Active.Budget), Integral)))),
        (Derivative, "Numerical derivative at a point with Richardson extrapolation", (e, _) => Run(e, "nderivative", Derivative, 3, args => OnPoint(args, Derivative, (f, at) => Report(FiniteDifferences.Richardson(f, at, Math.Max(0.1, Math.Abs(at) * 0.1), NumericalSettings.Active.Budget), Derivative)))),
        (Minimum, "Numerical minimum of f(x) on an interval, reported as the location of the minimum (Brent's method)", (e, _) => Run(e, "nminimize", Minimum, 4, args => OnFunction(args, Minimum, (f, a, b) => Minimize(f, a, b)))),
        (Interpolation, "Natural cubic spline through data points, evaluated at one value", (e, _) => Run(e, "ninterpolate", Interpolation, 3, args => Interpolate(args))),
        (LinearProgramMaximum, "Exact linear program: maximize c.x subject to A x <= b and x >= 0", (e, _) => Run(e, "lpmax", LinearProgramMaximum, 3, args => SolveLp(args, true, LinearProgramMaximum))),
        (LinearProgramMinimum, "Exact linear program: minimize c.x subject to A x >= b and x >= 0", (e, _) => Run(e, "lpmin", LinearProgramMinimum, 3, args => SolveLp(args, false, LinearProgramMinimum)))
    ];

    public static bool IsNumericalCall(string name)
        => name.ToLowerInvariant() is "nroot" or "nintegral" or "nderivative" or "nminimize" or "ninterpolate" or "lpmax" or "lpmin";

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int arguments, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length == arguments
            ? body(call.Arguments)
            : SymbolicResult.Failed($"The {operation} operation expects {name} with {arguments} arguments.", operation);

    private static SymbolicResult Report(NumericalOutcome<double> outcome, string operation)
        => outcome.Converged && double.IsFinite(outcome.Value)
            ? SymbolicResult.Evaluated(Outside(outcome.Value) ? Scientific(outcome.Value) : Number(outcome.Value), operation)
            : SymbolicResult.Failed($"{outcome.Method}: {outcome.Status}. {outcome.Diagnostic}", operation);

    /// <summary>A value too large or small for a decimal is shown as mantissa times a power of ten, so it is neither refused nor rounded to zero.</summary>
    private static ExpressionNode Scientific(double value)
    {
        var exponent = (long)Math.Floor(Math.Log10(Math.Abs(value)));
        var mantissa = value / Math.Pow(10, exponent);
        if (!double.IsFinite(mantissa)) { exponent--; mantissa = value / Math.Pow(10, exponent); }
        return Ex.Mul(Number(mantissa), Ex.Pow(Ex.Int(10), exponent));
    }

    /// <summary>A decimal keeps 28 places, so below 1e-11 it holds fewer than the 17 significant digits of a double and below 1e-28 none; above 7e28 it overflows.</summary>
    private static bool Outside(double value) => value != 0 && (Math.Abs(value) > 7e28 || Math.Abs(value) < 1e-11);

    /// <summary>A measured number is shown as a decimal, not as the long fraction that happens to equal it. A magnitude a decimal cannot hold keeps its digits as mantissa times a power of ten.</summary>
    internal static ExpressionNode Number(double value)
        => value == Math.Floor(value) && Math.Abs(value) < 1e15
            ? Ex.Int((long)value)
            : Outside(value)
                ? Scientific(value)
                : decimal.TryParse(value.ToString("R", System.Globalization.CultureInfo.InvariantCulture), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var d)
                ? LiteralExpression.Decimal(d)
                : Ex.Literal(value);

    internal static bool TryConstant(ExpressionNode node, out double value)
    {
        value = double.NaN;
        if (!DoubleFunction.TryCompile(node, "\u0001", out var f, out _)) return false;
        try { value = f(0); } catch (Exception) { return false; }
        return double.IsFinite(value);
    }

    private static SymbolicResult OnFunction(ImmutableArray<ExpressionNode> args, string operation, Func<Func<double, double>, double, double, SymbolicResult> body)
    {
        if (args[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", operation);
        if (!DoubleFunction.TryCompile(args[0], variable.Name, out var f, out var diagnostic)) return SymbolicResult.Failed(diagnostic, operation);
        if (!TryConstant(args[2], out var a) || !TryConstant(args[3], out var b)) return SymbolicResult.Failed("The interval ends must be finite numbers.", operation);
        return body(f, a, b);
    }

    private static SymbolicResult OnPoint(ImmutableArray<ExpressionNode> args, string operation, Func<Func<double, double>, double, SymbolicResult> body)
    {
        if (args[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", operation);
        if (!DoubleFunction.TryCompile(args[0], variable.Name, out var f, out var diagnostic)) return SymbolicResult.Failed(diagnostic, operation);
        if (!TryConstant(args[2], out var at)) return SymbolicResult.Failed("The evaluation point must be a finite number.", operation);
        return body(f, at);
    }

    private static bool TryVector(ExpressionNode node, out double[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } vector) return false;
        var list = new double[vector.Arguments.Length];
        for (var i = 0; i < list.Length; i++) if (!TryConstant(vector.Arguments[i], out list[i])) return false;
        values = list;
        return true;
    }

    private static bool TryRationalVector(ExpressionNode node, out Rational[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } vector) return false;
        var list = new Rational[vector.Arguments.Length];
        for (var i = 0; i < list.Length; i++) if (!Ex.TryRational(vector.Arguments[i], out list[i])) return false;
        values = list;
        return true;
    }

    private static SymbolicResult Minimize(Func<double, double> f, double a, double b)
    {
        var settings = NumericalSettings.Active;
        // Brent finds a local minimum of whatever basin it starts in. Sampling first and bracketing the lowest sample puts it in the deepest basin the grid can see.
        var (grid, bestIndex, ties) = SampleForMinimum(f, a, b, Math.Max(MinimumGrid, settings.Budget.MaximumEvaluations / 2));
        double lo = a, hi = b;
        var width = (b - a) / grid;
        var best = bestIndex == grid ? b : a + bestIndex * width;
        // Brent's first point is the golden-section point of its bracket. Placing the bracket so that point is the lowest sample, with at least one sample
        // spacing on each side, means Brent starts from the best value the grid saw and only ever moves to a point that is no higher.
        if (bestIndex >= 0) { lo = Math.Max(a, best - width); hi = Math.Min(b, best + width * (1 - GoldenSection) / GoldenSection); }
        var found = Optimizers.BrentMinimize(f, lo, hi, settings.Tolerance, settings.Budget);
        if (!found.Converged || !double.IsFinite(found.Value)) return Report(found, Minimum);
        var location = found.Value;
        // A bracket clipped at an end of the interval no longer starts at the lowest sample; a sample lower than Brent's answer is the better location.
        if (bestIndex >= 0 && !(Safe(f, location) <= Safe(f, best))) location = best;
        if (settings.PolishMinimumLocation) location = PolishLocation(f, a, b, location, settings);
        var notes = new List<string>
        {
            $"The interval was sampled at {grid + 1} evenly spaced points {width:G3} apart and the search started at the lowest of them. This is the lowest minimum found, not a proven global minimum: a dip narrower than the spacing between samples can be missed."
        };
        if (grid > MinimumGrid) notes.Add($"Several samples shared the lowest value, so the grid was refined from {MinimumGrid} to {grid} intervals to look for a lower point between them.");
        if (ties > 1) notes.Add($"Even on the finest grid {ties} samples shared the lowest value, so the search started at the first of them; a minimum near the others was not examined.");
        var result = settings.MinimumReport switch
        {
            MinimumReport.Value => SymbolicResult.Evaluated(Number(f(location)), Minimum),
            MinimumReport.Both => SymbolicResult.Evaluated(Ex.Fn("vector", Number(location), Number(f(location))), Minimum),
            _ => SymbolicResult.Evaluated(Number(location), Minimum)
        };
        return result with { Notes = notes };
    }

    private const int MinimumGrid = 200;
    private const double GoldenSection = 0.3819660112501051;

    private static double Safe(Func<double, double> f, double x)
    {
        try { var y = f(x); return double.IsFinite(y) ? y : double.NaN; }
        catch (Exception) { return double.NaN; }
    }

    /// <summary>
    /// Samples f on an even grid of <see cref="MinimumGrid"/> intervals and returns the index of the lowest finite sample. When that lowest value is shared
    /// by more than one sample the grid has not told the basins apart (a function that is flat at its sampled points, such as 1 - exp(-((x - c)/s)^2) with
    /// s far below the spacing, gives the same value everywhere it is sampled), so the grid is halved, evaluating only the new midpoints, until the lowest
    /// value is unique or the next grid would pass <paramref name="maximumSamples"/>.
    /// </summary>
    private static (int Intervals, int BestIndex, int Ties) SampleForMinimum(Func<double, double> f, double a, double b, int maximumSamples)
    {
        double Sample(int index, int intervals) => Safe(f, index == intervals ? b : a + index * ((b - a) / intervals));
        var intervals = MinimumGrid;
        var values = new double[intervals + 1];
        for (var i = 0; i <= intervals; i++) values[i] = Sample(i, intervals);
        var samples = intervals + 1;
        while (true)
        {
            var bestIndex = -1;
            var bestValue = double.PositiveInfinity;
            var ties = 0;
            for (var i = 0; i < values.Length; i++)
            {
                if (!double.IsFinite(values[i])) continue;
                if (values[i] < bestValue) { bestValue = values[i]; bestIndex = i; ties = 1; }
                else if (values[i] == bestValue) ties++;
            }
            if (ties <= 1 || samples + intervals > maximumSamples || intervals > int.MaxValue / 4) return (intervals, bestIndex, ties);
            var finer = new double[2 * intervals + 1];
            for (var i = 0; i <= intervals; i++) finer[2 * i] = values[i];
            for (var i = 0; i < intervals; i++) finer[2 * i + 1] = Sample(2 * i + 1, 2 * intervals);
            samples += intervals;
            intervals *= 2;
            values = finer;
        }
    }

    /// <summary>
    /// A minimizer that compares function values cannot place the minimum much closer than the square root of machine precision, because the function is flat there.
    /// The derivative changes sign across the minimum, so a root of the derivative on a small window around it fixes the location much more tightly.
    /// The window is only used when the sign really changes and the answer stays inside the interval; otherwise the minimizer's own location stands.
    /// </summary>
    private static double PolishLocation(Func<double, double> f, double a, double b, double location, NumericalSettings settings)
    {
        var half = Math.Max(1e-6 * (b - a), 1e-7);
        var low = Math.Max(a, location - half);
        var high = Math.Min(b, location + half);
        double Slope(double x) => FiniteDifferences.Richardson(f, x, Math.Max(1e-3, Math.Abs(x) * 1e-3), settings.Budget) is { Converged: true } d ? d.Value : double.NaN;
        var left = Slope(low);
        var right = Slope(high);
        if (!double.IsFinite(left) || !double.IsFinite(right) || left * right >= 0) return location;
        var polished = RootFinders.Brent(Slope, low, high, settings.Tolerance, settings.Budget);
        return polished.Converged && double.IsFinite(polished.Value) && polished.Value >= a && polished.Value <= b && f(polished.Value) <= f(location) + 1e-15 * Math.Abs(f(location))
            ? polished.Value
            : location;
    }

    private static SymbolicResult Interpolate(ImmutableArray<ExpressionNode> args)
    {
        if (!TryVector(args[0], out var xs) || !TryVector(args[1], out var ys)) return SymbolicResult.Failed("The data must be vector(...) of numbers for the x values and the y values.", Interpolation);
        if (!TryConstant(args[2], out var at)) return SymbolicResult.Failed("The evaluation point must be a finite number.", Interpolation);
        var built = NumericalMethods.Interpolation.Create(InterpolationKind.NaturalSpline, xs, ys);
        if (built.Value is null) return SymbolicResult.Failed(built.Diagnostic ?? "The data could not be interpolated.", Interpolation);
        var result = built.Value.Evaluate(at);
        return result.Extrapolated || !double.IsFinite(result.Value)
            ? SymbolicResult.Failed("The point lies outside the data range, and extrapolation is refused by default.", Interpolation)
            : SymbolicResult.Evaluated(Number(result.Value), Interpolation);
    }

    private static SymbolicResult SolveLp(ImmutableArray<ExpressionNode> args, bool maximize, string operation)
    {
        if (!TryRationalVector(args[0], out var objective)) return SymbolicResult.Failed("The objective must be vector(...) of rational numbers.", operation);
        if (args[1] is not MatrixExpression matrix) return SymbolicResult.Failed("The constraint coefficients must be a matrix object.", operation);
        if (!TryRationalVector(args[2], out var rhs) || rhs.Length != matrix.Rows) return SymbolicResult.Failed("The right-hand side must be vector(...) with one rational entry per matrix row.", operation);
        var constraints = new LpConstraint[matrix.Rows];
        for (var i = 0; i < matrix.Rows; i++)
        {
            var row = new Rational[matrix.Columns];
            for (var j = 0; j < matrix.Columns; j++) if (!Ex.TryRational(matrix[i, j], out row[j])) return SymbolicResult.Failed("Every constraint coefficient must be a rational number.", operation);
            constraints[i] = new([.. row], maximize ? LpRelation.LessOrEqual : LpRelation.GreaterOrEqual, rhs[i]);
        }
        var solution = maximize ? LinearProgramming.Maximize(objective, constraints) : LinearProgramming.Minimize(objective, constraints);
        if (solution.Status != LpStatus.Optimal) return SymbolicResult.Failed($"The linear program is {solution.Status}. {solution.Diagnostic}", operation);
        return SymbolicResult.Evaluated(Ex.Fn("vector", solution.X.Select(static v => Ex.Rat(v)).ToArray()), operation);
    }
}
