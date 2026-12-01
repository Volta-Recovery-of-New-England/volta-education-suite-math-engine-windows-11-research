using VoltaMathEngine.SpecialFunctions;
using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Acceleration;

/// <summary>
/// Calculator calls for convergence acceleration and asymptotics: romberg and richardson (extrapolation), aitken, wynn, levin, eulertransform and
/// accelerate (sequence transformations of partial sums), cesaro, abelsum and borelsum (summability methods, each named), filon, oscint, pvquad and finitepart
/// (oscillatory and singular integrals under a named interpretation), coefasym (coefficient asymptotics by singularity analysis) and recasym (the
/// asymptotics of a second-order recurrence). Inputs are lists of numbers and expressions in one variable. A floating-point value is never certified.
/// </summary>
internal static class AccelerationOperations
{
    internal const string RombergName = "romberg-integration";
    internal const string RichardsonName = "richardson-extrapolation";
    internal const string AitkenName = "aitken-delta-squared";
    internal const string WynnName = "wynn-epsilon";
    internal const string LevinName = "levin-transformation";
    internal const string EulerName = "euler-transform";
    internal const string AccelerateName = "sequence-acceleration";
    internal const string CesaroName = "cesaro-mean";
    internal const string AbelName = "abel-summation";
    internal const string BorelName = "borel-summation";
    internal const string FilonName = "filon-oscillatory-integral";
    internal const string GeneralPhaseName = "general-phase-oscillatory-integral";
    internal const string PrincipalValueName = "principal-value-quadrature";
    internal const string FinitePartName = "hadamard-finite-part";
    internal const string CoefficientName = "coefficient-asymptotics";
    internal const string RecurrenceName = "recurrence-asymptotics";

    /// <summary>The most terms generated from an expression in n.</summary>
    internal const int MaximumGeneratedTerms = 100_000;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (RombergName, "Romberg integration with the ratio test that decides whether extrapolation is valid: romberg(f, x, a, b) or romberg(f, x, a, b, levels)", (e, _) => Guard(e, RombergName, "romberg", 4, 5, Romberg)),
        (RichardsonName, "Richardson extrapolation of values at steps h, h/t, h/t², … under a declared error expansion: richardson(vector(A0, A1, …), t, p) or with vector(p1, p2, …)", (e, _) => Guard(e, RichardsonName, "richardson", 3, 3, Richardson)),
        (AitkenName, "Aitken's Δ² on the last three partial sums, after classifying the convergence: aitken(vector(s0, s1, …))", (e, _) => Guard(e, AitkenName, "aitken", 1, 1, Aitken)),
        (WynnName, "Wynn's ε algorithm on partial sums, an even column from the last or first window: wynn(vector(s0, …)), wynn(vector(…), 4) or wynn(vector(…), 4, first)", (e, _) => Guard(e, WynnName, "wynn", 1, 3, Wynn)),
        (LevinName, "Levin's u, t or v transformation of partial sums, β = 1: levin(vector(s0, s1, …), u)", (e, _) => Guard(e, LevinName, "levin", 1, 2, Levin)),
        (EulerName, "The Euler transform of the alternating series Σ (−1)ᵏaₖ from its magnitudes: eulertransform(vector(a0, a1, …))", (e, _) => Guard(e, EulerName, "eulertransform", 1, 1, EulerTransform)),
        (AccelerateName, "Classifies a sequence of partial sums and applies the transformation for its class: accelerate(vector(s0, s1, …))", (e, _) => Guard(e, AccelerateName, "accelerate", 1, 1, Accelerate)),
        (CesaroName, "The Cesàro (C, 1) mean of the partial sums of a finite list of terms, exact for fractions: cesaro(vector(a0, a1, …)) or cesaro(a, n, N)", (e, _) => Guard(e, CesaroName, "cesaro", 1, 3, Cesaro)),
        (AbelName, "The Abel sum lim Σ aₙrⁿ as r → 1⁻, or Σ aₙrⁿ at one r: abelsum(a, n) or abelsum(a, n, r)", (e, _) => Guard(e, AbelName, "abelsum", 2, 3, Abel)),
        (BorelName, "The Borel–Padé sum of Σ aₙxⁿ with best truncation and the Stokes-line check: borelsum(a, n, x), borelsum(a, n, x, N) or borelsum(vector(a0, …), x)", (e, _) => Guard(e, BorelName, "borelsum", 2, 4, Borel)),
        (FilonName, "∫ g(x)·cos(ωx) or g(x)·sin(ωx) over [a, b] by a Filon-type rule on Chebyshev roots: filon(g, x, a, b, ω), filon(g, x, a, b, ω, sin) or with a degree", (e, _) => Guard(e, FilonName, "filon", 5, 7, Filon)),
        (GeneralPhaseName, "∫ g(x)·cos(ωφ(x)) or g(x)·sin(ωφ(x)) over [a, b] for a general phase φ, split at its stationary points and integrated by convergent quadrature: oscint(g, x, a, b, ω, φ) or oscint(g, x, a, b, ω, φ, sin)", (e, _) => Guard(e, GeneralPhaseName, "oscint", 6, 7, GeneralPhase)),
        (PrincipalValueName, "The Cauchy principal value of ∫ f over (a, b) across a simple pole at c, by symmetric subtraction: pvquad(f, x, a, b, c)", (e, _) => Guard(e, PrincipalValueName, "pvquad", 5, 5, PrincipalValue)),
        (FinitePartName, "The Hadamard finite part of ∫₀ᵇ xˢ g(x) dx by analytic continuation in s: finitepart(g, x, b, s)", (e, _) => Guard(e, FinitePartName, "finitepart", 4, 4, FinitePart)),
        (CoefficientName, "The leading asymptotics of the coefficients [zⁿ]f by singularity analysis, optionally evaluated at N: coefasym(f, z) or coefasym(f, z, N)", (e, _) => Guard(e, CoefficientName, "coefasym", 2, 3, Coefficients)),
        (RecurrenceName, "The formal solutions ρⁿn^α of p2(n)w(n+2) + p1(n)w(n+1) + p0(n)w(n) = 0, with an optional forward check: recasym(vector(p2, p1, p0), n) or with vector(w0, w1) and N", (e, _) => Guard(e, RecurrenceName, "recasym", 2, 4, Recurrence)),
    ];

    private sealed class Stop(string code, string message) : Exception(message)
    {
        public string Code { get; } = code;
    }

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Stop stop) { return Refused(operation, stop.Code, stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Refused(string operation, string code, string text) => SymbolicResult.Failed($"{code}: {text}", operation);

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G3(double value) => value.ToString("G3", CultureInfo.InvariantCulture);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    private static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new Stop(AccelerationCodes.InvalidArgument, $"The {what} must be a variable name.");

    private static double Number(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) ? value : throw new Stop(AccelerationCodes.InvalidArgument, $"The {what} must be a finite number.");

    private static int Count(ExpressionNode node, string what, int minimum, int maximum)
    {
        var value = Number(node, what);
        if (value != Math.Floor(value) || value < minimum || value > maximum)
            throw new Stop(AccelerationCodes.InvalidArgument, $"The {what} must be a whole number from {minimum} to {maximum}.");
        return (int)value;
    }

    private static Func<double, double> Function(ExpressionNode body, string variable)
        => DoubleFunction.TryCompile(body, variable, out var f, out var diagnostic) ? f : throw new Stop(AccelerationCodes.InvalidArgument, diagnostic);

    private static IReadOnlyList<ExpressionNode> Entries(ExpressionNode node, string what)
        => node is FunctionExpression { Name: "vector", Arguments: var items } ? items : throw new Stop(AccelerationCodes.InvalidArgument, $"The {what} is given as vector(…).");

    private static double[] Numbers(ExpressionNode node, string what)
    {
        var items = Entries(node, what);
        if (items.Count > MaximumGeneratedTerms) throw new Stop(AccelerationCodes.ResourceLimited, $"At most {MaximumGeneratedTerms} entries are accepted.");
        var values = new double[items.Count];
        for (var i = 0; i < items.Count; i++)
            if (!NumericalOperations.TryConstant(items[i], out values[i]))
                throw new Stop(AccelerationCodes.InvalidDomain, $"Entry {i} of the {what} is not a finite number.");
        return values;
    }

    /// <summary>Terms a(0), a(1), … of an expression in n; NaN where it is undefined.</summary>
    private static Func<int, double> Terms(ExpressionNode body, string variable)
    {
        if (DoubleFunction.TryCompile(body, variable, out var f, out _)) return n => f(n);
        // Some terms, such as n!, are defined only at whole numbers; they are evaluated by substituting each n.
        var evaluator = new NumericalEvaluator();
        return n => evaluator.Evaluate(Ex.Substitute(body, variable, LiteralExpression.Integer(n))) is { IsSuccess: true, Value: { } value } ? value.ToDouble() : double.NaN;
    }

    // ---- extrapolation -----------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Romberg(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var a = Number(call.Arguments[2], "lower limit");
        var b = Number(call.Arguments[3], "upper limit");
        var levels = call.Arguments.Length == 5 ? Count(call.Arguments[4], "number of levels", 3, Extrapolation.MaximumLevels) : Extrapolation.MaximumLevels;
        var result = Extrapolation.Romberg(Function(call.Arguments[0], x), a, b, levels);
        if (result.Refusal is { } code) return Refused(RombergName, code, result.Message);
        var panels = 1 << (result.Trapezoid.Length - 1);
        var notes = new List<string>();
        if (result.Accelerated)
        {
            notes.Add($"numerical: the ratio test passed, (T(h) − T(h/2))/(T(h/2) − T(h/4)) = {G(result.Ratio)}, near 4, so the trapezoid error has an expansion in h² and Richardson's tableau applies.");
            notes.Add($"Romberg R({result.Table.Length - 1}, {result.Table.Length - 1}) from {panels} panels. Error figure: {G3(result.ErrorEstimate)}, the change of the last diagonal entry; it is an estimate, not a bound.");
            notes.Add($"Diagonal: {string.Join(", ", result.Table.Select((row, j) => G(row[j])))}.");
            notes.Add(result.Message);
            return Report(RombergName, NumericalOperations.Number(result.Value), result.Converged ? ApproximationStatus.Numerical : ApproximationStatus.ResourceLimited, notes);
        }
        notes.Add($"{AccelerationCodes.NotAccelerated}: {result.Message}");
        notes.Add($"Error figure: {G3(result.ErrorEstimate)}, the change of the last trapezoid value; it is an estimate, not a bound.");
        return Report(RombergName, NumericalOperations.Number(result.Value), ApproximationStatus.Unverified, notes);
    }

    private static SymbolicResult Richardson(FunctionExpression call)
    {
        var values = Numbers(call.Arguments[0], "values");
        var ratio = Number(call.Arguments[1], "step ratio");
        var exponents = call.Arguments[2] is FunctionExpression { Name: "vector" } ? Numbers(call.Arguments[2], "exponents") : [Number(call.Arguments[2], "exponent")];
        var result = Extrapolation.Richardson(values, ratio, exponents);
        if (result.Refusal is { } code) return Refused(RichardsonName, code, result.Message);
        return Report(RichardsonName, NumericalOperations.Number(result.Value), ApproximationStatus.Conditional,
        [
            $"{AccelerationCodes.ExpansionAssumed}: the value rests on the declared expansion A(h) = A + Σ cₖh^(pₖ) with exponents {string.Join(", ", exponents.Select(G))} and step ratio {G(ratio)}, which was not checked against the data.",
            $"{result.Message} Error figure: {G3(result.ErrorEstimate)}, the change made by the last column; it is an estimate, not a bound.",
        ]);
    }

    // ---- sequence transformations ------------------------------------------------------------------------------------------------------------------

    /// <summary>The most entries the exact rerun takes; beyond it the exact tables grow too slowly to finish in reasonable time.</summary>
    internal const int MaximumExactEntries = 64;

    /// <summary>
    /// An exact rerun: the value with its estimate, and, when they differ from the double-precision run's, the window it was built from and the
    /// sentence describing it.
    /// </summary>
    private delegate (ExactTransformValue Value, string? Window, string? Message)? ExactRun(Rational[] entries);

    /// <summary>The double-precision ε table was cut short by a difference that rounded to zero, which an exact rerun may not meet.</summary>
    private static bool RoundingStopped(TransformResult result) => !result.Accelerated && result.Message.StartsWith("A zero difference", StringComparison.Ordinal);

    private static SymbolicResult Transformed(string operation, TransformResult result, ExpressionNode input, ExactRun exact, string? method = null)
    {
        if (result.Refusal is { } code && code != AccelerationCodes.NotAccelerated) return Refused(operation, code, result.Message);
        var notes = new List<string>();
        if (RoundingStopped(result) && Raise(result, input, exact) is { } rescued)
        {
            if (method is not null) notes.Add($"Method chosen from the class: {method}.");
            notes.Add($"In double precision, {char.ToLowerInvariant(result.Message[0])}{result.Message[1..].Replace("; the last partial sum is returned.", ".", StringComparison.Ordinal)} In exact arithmetic the differences are not zero, so the table was built exactly.");
            notes.Add($"{rescued.Message} Window used: {rescued.Window}.");
            if (result.Classification.Class != ConvergenceClass.Undetermined) notes.Add($"Convergence: {result.Classification.Class.ToString().ToLowerInvariant()}. {result.Classification.Reason}");
            foreach (var note in rescued.Notes)
            {
                if (!note.StartsWith("The double-precision run", StringComparison.Ordinal)) notes.Add(note);
                else if (NumericalOperations.TryConstant(rescued.Answer, out var exactValue))
                    notes.Add($"The double-precision run returns the last partial sum, {G(result.Value)}, which differs from the exact value by {G3(Math.Abs(exactValue - result.Value))}.");
            }
            return Report(operation, rescued.Answer, ApproximationStatus.Numerical, notes);
        }
        if (!result.Accelerated)
        {
            notes.Add($"{AccelerationCodes.NotAccelerated}: {result.Message} The input's last value is returned.");
            if (double.IsFinite(result.Reference)) notes.Add($"For comparison, the transformation itself gives {G(result.Reference)}.");
            return Report(operation, NumericalOperations.Number(result.Value), ApproximationStatus.Unverified, notes);
        }
        if (method is not null) notes.Add($"Method chosen from the class: {method}.");
        var raised = Raise(result, input, exact);
        notes.Add($"{raised?.Message ?? result.Message} Window used: {raised?.Window ?? result.Window}.");
        if (result.Classification.Class != ConvergenceClass.Undetermined) notes.Add($"Convergence: {result.Classification.Class.ToString().ToLowerInvariant()}. {result.Classification.Reason}");
        if (raised is null)
        {
            notes.Add(PrecisionNote(input));
            notes.Add($"Error figure: {G3(result.ErrorEstimate)}, the difference between the last two accelerated values; it is an estimate, not a bound.");
            var status = double.IsFinite(result.ErrorEstimate) ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
            return Report(operation, NumericalOperations.Number(result.Value), status, notes);
        }
        notes.AddRange(raised.Notes);
        return Report(operation, raised.Answer, ApproximationStatus.Numerical, notes);
    }

    private sealed record RaisedValue(ExpressionNode Answer, string Window, string Message, IReadOnlyList<string> Notes);

    /// <summary>
    /// Reruns an accepted transformation in exact rational arithmetic when every entry is an exact rational, so no rounding enters the computation. An
    /// entry typed as a decimal is taken at its face value and treated as rounded to its last digit: the result is recomputed with each such entry moved
    /// by half a unit in that digit, and the sum of the changes is added to the error figure, since an exact computation still carries the rounding of
    /// its input. Null when the rerun does not apply; <see cref="PrecisionNote"/> then says why.
    /// </summary>
    private static RaisedValue? Raise(TransformResult result, ExpressionNode input, ExactRun exact)
    {
        if (ExactEntries(input) is not { } entries) return null;
        try
        {
            if (exact(entries.Values) is not { } main) return null;
            var value = main.Value.Value;
            var rounding = Rational.Zero;
            for (var j = 0; j < entries.Values.Length; j++)
            {
                if (entries.Rounding[j] == Rational.Zero) continue;
                var moved = (Rational[])entries.Values.Clone();
                moved[j] = moved[j] + entries.Rounding[j];
                if (exact(moved) is not { } perturbed) return null;
                rounding = rounding + ExactTransforms.Abs(perturbed.Value.Value - value);
            }
            var error = main.Value.Estimate + rounding;
            var digits = 28;
            if (value != Rational.Zero && error != Rational.Zero)
                digits = Math.Clamp((int)Math.Floor(ExactTransforms.Log10(value) - ExactTransforms.Log10(error)) + 2, 17, 28);
            ExpressionNode answer = ExactTransforms.ToDecimal(value, digits) is { } shown ? LiteralExpression.Decimal(shown) : NumericalOperations.Number(value.ToDouble());
            var notes = new List<string>();
            var drift = Math.Abs(value.ToDouble() - result.Value);
            notes.Add(entries.Rounding.Any(r => r != Rational.Zero)
                ? $"Precision: the entries were taken at their decimal values and the transformation was carried out in exact rational arithmetic, so no rounding enters the computation itself. Rounding each decimal entry by half a unit in its last digit moves the result by {G3(rounding.ToDouble())} in all; that figure is added to the error figure."
                : "Precision: the entries are exact fractions, so the transformation was carried out in exact rational arithmetic and no rounding error enters; what remains is the transformation's own error.");
            var window = main.Window ?? result.Window;
            notes.Add(window == result.Window
                ? $"The double-precision run gives {G(result.Value)}, which differs from the exact value by {G3(drift)}."
                : $"The double-precision run, whose table rounding cut short at the window {result.Window}, gives {G(result.Value)}, which differs from the exact value by {G3(drift)}.");
            var figure = rounding == Rational.Zero
                ? "the difference between the last two accelerated values"
                : "the difference between the last two accelerated values plus the effect of rounding the decimal entries";
            notes.Add($"Error figure: {G3(error.ToDouble())}, {figure}; it is an estimate, not a bound.");
            return new(answer, window, main.Message ?? result.Message, notes);
        }
        catch (ExactTooLargeException)
        {
            return null;
        }
    }

    private static string PrecisionNote(ExpressionNode input)
    {
        if (ExactEntries(input) is null)
            return Entries(input, "entries").Count > MaximumExactEntries
                ? $"Precision: double precision only; the exact rerun takes at most {MaximumExactEntries} entries."
                : "Precision: double precision only; an exact rerun needs every entry to be a whole number, a fraction or a decimal number.";
        return $"Precision: double precision only; the exact rerun outgrew its limit of {ExactTransforms.MaximumBits} bits per number.";
    }

    /// <summary>
    /// The entries as exact rationals with the rounding of each: half a unit in the last digit for an entry written as a decimal, zero for whole numbers
    /// and fractions. Null when an entry is anything else, such as √2 or π, or a decimal inside a larger expression, whose rounding is not one digit.
    /// </summary>
    private static (Rational[] Values, Rational[] Rounding)? ExactEntries(ExpressionNode node)
    {
        var items = Entries(node, "entries");
        if (items.Count > MaximumExactEntries) return null;
        var values = new Rational[items.Count];
        var rounding = new Rational[items.Count];
        for (var i = 0; i < items.Count; i++)
        {
            var item = items[i] is UnaryExpression { Operator: "-", Operand: var operand } ? operand : items[i];
            if (item is LiteralExpression { LiteralKind: LiteralKind.Decimal, Value: var text })
            {
                if (!decimal.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var number)) return null;
                var scale = (decimal.GetBits(number)[3] >> 16) & 0xFF;
                rounding[i] = new Rational(BigInteger.One, 2 * BigInteger.Pow(10, scale));
            }
            else
            {
                if (ContainsDecimal(items[i])) return null;
                rounding[i] = Rational.Zero;
            }
            if (!Ex.TryRational(items[i], out values[i])) return null;
        }
        return (values, rounding);
    }

    private static bool ContainsDecimal(ExpressionNode node)
        => node is LiteralExpression { LiteralKind: LiteralKind.Decimal } || node.Children.Any(ContainsDecimal);

    private static SymbolicResult Aitken(FunctionExpression call)
        => Transformed(AitkenName, SequenceTransforms.Aitken(Numbers(call.Arguments[0], "partial sums")), call.Arguments[0],
            s => ExactTransforms.Aitken(s) is { } v ? (v, null, null) : null);

    private static SymbolicResult Wynn(FunctionExpression call)
    {
        var s = Numbers(call.Arguments[0], "partial sums");
        int? order = call.Arguments.Length >= 2 ? Count(call.Arguments[1], "ε order", 2, 1000) : null;
        var last = true;
        if (call.Arguments.Length == 3)
        {
            last = Word(call.Arguments[2]) switch
            {
                "last" => true,
                "first" => false,
                _ => throw new Stop(AccelerationCodes.InvalidArgument, "The window is first or last."),
            };
        }
        return Transformed(WynnName, SequenceTransforms.Wynn(s, order, last), call.Arguments[0], exact => ExactWynn(exact, order, last));
    }

    /// <summary>The exact ε entry; with no order given, the highest even column of the exact table, which rounding can no longer cut short.</summary>
    private static (ExactTransformValue, string?, string?)? ExactWynn(Rational[] s, int? order, bool last)
    {
        var column = order ?? ExactTransforms.HighestEvenColumn(s);
        if (column < 2 || ExactTransforms.Wynn(s, column, last) is not { } value) return null;
        var index = last ? s.Length - 1 - column : 0;
        return (value, $"s_{index} … s_{index + column}", $"Wynn's ε algorithm, column {column}, built from the {(last ? "last" : "first")} {column + 1} partial sums.");
    }

    private static SymbolicResult Levin(FunctionExpression call)
    {
        var s = Numbers(call.Arguments[0], "partial sums");
        var kind = call.Arguments.Length == 2
            ? Word(call.Arguments[1]) switch
            {
                "u" => LevinKind.U,
                "t" => LevinKind.T,
                "v" => LevinKind.V,
                _ => throw new Stop(AccelerationCodes.InvalidArgument, "The Levin variant is u, t or v."),
            }
            : LevinKind.U;
        return Transformed(LevinName, SequenceTransforms.Levin(s, kind), call.Arguments[0], exact => ExactLevin(exact, kind));
    }

    private static (ExactTransformValue, string?, string?)? ExactLevin(Rational[] s, LevinKind kind)
        => ExactTransforms.Levin(s, kind, kind == LevinKind.V ? s.Length - 1 : s.Length) is { } v ? (v, null, null) : null;

    private static SymbolicResult EulerTransform(FunctionExpression call)
        => Transformed(EulerName, SequenceTransforms.EulerTransform(Numbers(call.Arguments[0], "terms")), call.Arguments[0], a => (ExactTransforms.Euler(a), null, null));

    private static SymbolicResult Accelerate(FunctionExpression call)
    {
        var (result, method) = SequenceTransforms.Accelerate(Numbers(call.Arguments[0], "partial sums"));
        ExactRun exact = method switch
        {
            "levin u" => s => ExactLevin(s, LevinKind.U),
            "wynn" => s => ExactWynn(s, null, true),
            _ => _ => null,
        };
        return Transformed(AccelerateName, result, call.Arguments[0], exact, method);
    }

    // ---- summability -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Cesaro(FunctionExpression call)
    {
        double[] terms;
        Rational[]? exact = null;
        if (call.Arguments.Length == 1)
        {
            var items = Entries(call.Arguments[0], "terms");
            terms = Numbers(call.Arguments[0], "terms");
            var fractions = new Rational[items.Count];
            var allExact = true;
            for (var i = 0; i < items.Count && allExact; i++) allExact = Ex.TryRational(items[i], out fractions[i]);
            if (allExact) exact = fractions;
        }
        else if (call.Arguments.Length == 3)
        {
            var n = Variable(call.Arguments[1], "index variable");
            var last = Count(call.Arguments[2], "last index", 3, MaximumGeneratedTerms - 1);
            var term = Terms(call.Arguments[0], n);
            terms = new double[last + 1];
            for (var k = 0; k <= last; k++) terms[k] = term(k);
            // Whole numbers below 2⁵³ are exact in floating point, so their mean can be formed exactly.
            if (terms.All(t => t == Math.Floor(t) && Math.Abs(t) < 9e15)) exact = [.. terms.Select(t => new Rational(new BigInteger(t), BigInteger.One))];
        }
        else throw new Stop(AccelerationCodes.InvalidArgument, "cesaro takes vector(a0, a1, …) or a, n, N.");

        var result = Summability.Cesaro(terms, exact);
        if (result.Refusal is { } code) return Refused(CesaroName, code, result.Message);
        var notes = new List<string>
        {
            "Method: Cesàro (C, 1), the mean of the partial sums.",
            $"This is the mean of the {result.Terms} partial sums supplied, not the Cesàro sum: a finite list cannot prove that the means converge.",
            result.Message,
        };
        return result.Exact is { } fraction
            ? Report(CesaroName, Ex.Rat(fraction), ApproximationStatus.Exact, notes)
            : Report(CesaroName, NumericalOperations.Number(result.Value), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Abel(FunctionExpression call)
    {
        var n = Variable(call.Arguments[1], "index variable");
        var term = Terms(call.Arguments[0], n);
        SummationResult result;
        string head;
        if (call.Arguments.Length == 3)
        {
            var r = Number(call.Arguments[2], "Abel parameter r");
            result = Summability.AbelPower(term, r);
            head = $"Method: the Abel power series Σ aₙrⁿ at r = {G(r)}, not its limit.";
        }
        else
        {
            result = Summability.Abel(term);
            head = "Method: Abel summation, lim Σ aₙrⁿ as r → 1⁻.";
        }
        if (result.Refusal is { } code) return Refused(AbelName, code, result.Message);
        return Report(AbelName, NumericalOperations.Number(result.Value), result.Agreed ? ApproximationStatus.Numerical : ApproximationStatus.Unverified,
            [head, .. result.Notes, $"Error figure: {G3(result.ErrorEstimate)}; it is an estimate, not a bound."]);
    }

    private static SymbolicResult Borel(FunctionExpression call)
    {
        double[] coefficients;
        double x;
        if (call.Arguments[0] is FunctionExpression { Name: "vector" })
        {
            if (call.Arguments.Length != 2) throw new Stop(AccelerationCodes.InvalidArgument, "With a list of coefficients, borelsum takes vector(a0, a1, …) and x.");
            coefficients = Numbers(call.Arguments[0], "coefficients");
            x = Number(call.Arguments[1], "point x");
        }
        else
        {
            if (call.Arguments.Length < 3) throw new Stop(AccelerationCodes.InvalidArgument, "borelsum takes a, n, x and an optional number of terms N.");
            var n = Variable(call.Arguments[1], "index variable");
            x = Number(call.Arguments[2], "point x");
            var count = call.Arguments.Length == 4 ? Count(call.Arguments[3], "number of terms", 4, RationalApproximation.MaximumPadeOrder + 1) : 24;
            var term = Terms(call.Arguments[0], n);
            coefficients = [.. Enumerable.Range(0, count).Select(term)];
            if (coefficients.Any(c => !double.IsFinite(c))) throw new Stop(AccelerationCodes.InvalidDomain, "A coefficient aₙ is not a finite number.");
        }
        var result = Summability.BorelPade(coefficients, x);
        if (result.Refusal is { } code) return Refused(BorelName, code, result.Message);
        var notes = new List<string>(result.Notes);
        var (pade, m, d) = Summability.DirectPade(coefficients, x);
        if (double.IsFinite(pade)) notes.Add($"For comparison, the direct Padé approximant [{m}/{d}] of Σ aₙxⁿ at x = {G(x)} is {G(pade)}.");
        notes.Add($"Error figure: {G3(result.ErrorEstimate)}, the difference between the two Padé orders; it is an estimate, not a bound.");
        return Report(BorelName, NumericalOperations.Number(result.Value), result.Agreed ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    // ---- integrals ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Integral(string operation, SingularIntegralResult result)
    {
        if (result.Refusal is { } code) return Refused(operation, code, result.Message);
        return Report(operation, NumericalOperations.Number(result.Value), ApproximationStatus.Estimate,
        [
            $"Interpretation: {result.Interpretation}.",
            $"Method: {result.Method}.",
            result.Message,
            $"Error figure: {G3(result.ErrorEstimate)}; it is an estimate, not a bound.",
        ]);
    }

    private static SymbolicResult Filon(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var a = Number(call.Arguments[2], "lower limit");
        var b = Number(call.Arguments[3], "upper limit");
        var omega = Number(call.Arguments[4], "frequency ω");
        var sine = false;
        if (call.Arguments.Length >= 6)
        {
            sine = Word(call.Arguments[5]) switch
            {
                "cos" => false,
                "sin" => true,
                _ => throw new Stop(AccelerationCodes.InvalidArgument, "The sixth argument is cos or sin."),
            };
        }
        var degree = call.Arguments.Length == 7 ? Count(call.Arguments[6], "degree", 1, 1000) : OscillatoryIntegrals.DefaultDegree;
        return Integral(FilonName, OscillatoryIntegrals.Filon(Function(call.Arguments[0], x), a, b, omega, sine, degree));
    }

    private static SymbolicResult GeneralPhase(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var a = Number(call.Arguments[2], "lower limit");
        var b = Number(call.Arguments[3], "upper limit");
        var omega = Number(call.Arguments[4], "frequency ω");
        var sine = false;
        if (call.Arguments.Length == 7)
        {
            sine = Word(call.Arguments[6]) switch
            {
                "cos" => false,
                "sin" => true,
                _ => throw new Stop(AccelerationCodes.InvalidArgument, "The seventh argument is cos or sin."),
            };
        }
        // φ and its first six derivatives, symbolically, so the stationary points and their orders are read from exact derivatives.
        var phase = new List<Func<double, double>>();
        var current = call.Arguments[5];
        var differentiator = new CalculusDifferentiator();
        for (var k = 0; k <= GeneralPhaseIntegrals.MaximumOrder; k++)
        {
            if (k > 0)
            {
                var derivative = differentiator.Differentiate(current, x);
                if (!derivative.IsExact || derivative.Expression is null)
                    throw new Stop(AccelerationCodes.UnsupportedForm, $"The phase could not be differentiated {k} times symbolically, which locating its stationary points and their orders needs.");
                current = derivative.Expression;
            }
            phase.Add(Function(current, x));
        }
        var result = GeneralPhaseIntegrals.Integrate(Function(call.Arguments[0], x), phase, a, b, omega, sine);
        if (result.Integral.Refusal is { } code) return Refused(GeneralPhaseName, code, result.Integral.Message);
        var notes = new List<string>
        {
            $"Interpretation: {result.Integral.Interpretation}.",
            $"Method: {result.Integral.Method}.",
            result.Integral.Message,
        };
        if (result.StationaryPoints.Count == 0)
        {
            if (!result.ConstantPhase)
                notes.Add("Stationary points: none; φ′ does not vanish on the interval, so the integral falls like 1/ω, set by the ends.");
        }
        else
        {
            var oscillates = omega != 0;
            foreach (var point in result.StationaryPoints)
                notes.Add($"Stationary point at x = {G(point.X)}{(point.Endpoint ? ", an end of the interval" : "")}: order {point.Order}, so its contribution falls like ω^(−1/{point.Order}){(oscillates ? $"; its leading stationary-phase term is {G(point.Leading)}" : "")}.");
            notes.Add(oscillates
                ? $"The leading stationary-phase terms add to {G(result.StationaryPoints.Sum(p => p.Leading))}; they are the first term of an asymptotic series, shown for comparison, and the value above is the quadrature."
                : "With ω = 0 nothing oscillates, so no stationary-phase term is given.");
        }
        notes.Add($"Error figure: {G3(result.Integral.ErrorEstimate)}; it is an estimate, not a bound.");
        return Report(GeneralPhaseName, NumericalOperations.Number(result.Integral.Value), ApproximationStatus.Estimate, notes);
    }

    private static SymbolicResult PrincipalValue(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        return Integral(PrincipalValueName, OscillatoryIntegrals.PrincipalValue(Function(call.Arguments[0], x),
            Number(call.Arguments[2], "lower limit"), Number(call.Arguments[3], "upper limit"), Number(call.Arguments[4], "pole c")));
    }

    private static SymbolicResult FinitePart(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var b = Number(call.Arguments[2], "upper limit");
        var s = Number(call.Arguments[3], "exponent s");
        var g = call.Arguments[0];
        var f = Function(g, x);
        // Taylor coefficients gₖ = g⁽ᵏ⁾(0)/k! from symbolic derivatives, as many as come out exact, up to six past the ones subtracted.
        var needed = s > -1 ? 0 : (int)Math.Floor(-1 - s) + 1;
        var taylor = new List<double>();
        var current = g;
        double factorial = 1;
        for (var k = 0; k < needed + 6; k++)
        {
            if (k > 0)
            {
                factorial *= k;
                var next = FunctionSpaces.FractionalCalculus.Differentiate(current, x);
                if (next is null) break;
                current = next;
            }
            if (!NumericalOperations.TryConstant(Ex.Substitute(current, x, LiteralExpression.Integer(0)), out var value)) break;
            taylor.Add(value / factorial);
        }
        return Integral(FinitePartName, OscillatoryIntegrals.FinitePart(f, taylor, s, b));
    }

    // ---- asymptotics -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Coefficients(FunctionExpression call)
    {
        var z = Variable(call.Arguments[1], "second argument");
        var analysis = CoefficientAsymptotics.Analyze(call.Arguments[0], z);
        if (analysis.Refusal is { } code) return Refused(CoefficientName, code, analysis.Message);
        var n = Ex.Sym("n");
        ExpressionNode? answer = null;
        var used = new HashSet<int>();
        var parts = new List<string>();
        for (var i = 0; i < analysis.Contributions.Length; i++)
        {
            if (used.Contains(i)) continue;
            var c = analysis.Contributions[i];
            var gamma = RealSpecialFunctions.Gamma(-c.Beta);
            var power = Ex.Pow(n, NumericalOperations.Number(-c.Beta - 1));
            ExpressionNode term;
            if (Math.Abs(c.Zeta.Imaginary) <= 1e-12 * Complex.Abs(c.Zeta))
            {
                var coefficient = c.Constant.Real / gamma;
                term = Ex.Mul(Ex.Mul(NumericalOperations.Number(coefficient), Ex.Pow(NumericalOperations.Number(1 / c.Zeta.Real), n)), power);
                parts.Add($"ζ = {G(c.Zeta.Real)}, C = {G(c.Constant.Real)}, β = {G(c.Beta)}");
            }
            else
            {
                // A conjugate pair: 2|C| |ζ|⁻ⁿ cos(nθ − arg C)/Γ(−β) with ζ = |ζ|e^(iθ).
                var partner = Enumerable.Range(0, analysis.Contributions.Length).FirstOrDefault(j => j != i && !used.Contains(j)
                    && Complex.Abs(analysis.Contributions[j].Zeta - Complex.Conjugate(c.Zeta)) <= 1e-8 * Complex.Abs(c.Zeta), -1);
                if (partner < 0)
                    return Refused(CoefficientName, AccelerationCodes.UnsupportedForm, "A complex dominant singularity has no conjugate partner, so the coefficients are not real; complex coefficients are outside this release.");
                used.Add(partner);
                var amplitude = 2 * Complex.Abs(c.Constant) / gamma;
                var angle = c.Zeta.Phase;
                var phase = c.Constant.Phase;
                var cosine = Ex.Fn("cos", Ex.Sub(Ex.Mul(NumericalOperations.Number(angle), n), NumericalOperations.Number(phase)));
                term = Ex.Mul(Ex.Mul(Ex.Mul(NumericalOperations.Number(amplitude), Ex.Pow(NumericalOperations.Number(1 / Complex.Abs(c.Zeta)), n)), power), cosine);
                parts.Add($"ζ = {G(c.Zeta.Real)} ± {G(Math.Abs(c.Zeta.Imaginary))}i, |C| = {G(Complex.Abs(c.Constant))}, β = {G(c.Beta)}");
            }
            used.Add(i);
            answer = answer is null ? term : Ex.Add(answer, term);
        }
        var notes = new List<string>
        {
            $"{analysis.Status}: [zⁿ]f ~ the expression shown, from {analysis.Theorem}.",
            $"Dominant singularit{(parts.Count == 1 ? "y" : "ies")} on |z| = {G(analysis.Radius)}: {string.Join("; ", parts)}, with f ~ C(1 − z/ζ)^β there.",
            $"Error order: {analysis.ErrorOrder}.",
            "The constants are computed in floating point.",
        };
        notes.AddRange(analysis.Notes);
        if (call.Arguments.Length == 3)
        {
            var at = Count(call.Arguments[2], "index N", 1, 100_000_000);
            var scaled = analysis.ScaledLeading(at);
            // The size each singularity contributes on its own; conjugate pairs can cancel to rounding when their oscillating factor is zero at n.
            var size = analysis.Contributions.Sum(c => Complex.Abs(c.Constant) * Math.Pow(at, -c.Beta - 1) / Math.Abs(RealSpecialFunctions.Gamma(-c.Beta)));
            if (!(Math.Abs(scaled.Real) > 1e-9 * size))
                notes.Add($"At n = {at}: the leading terms of the dominant singularities cancel, so the coefficient is governed by the next order, which is not computed.");
            else
            {
                var log10 = Math.Log10(Math.Abs(scaled.Real)) - at * Math.Log10(analysis.Radius);
                var exponent = Math.Floor(log10);
                var mantissa = Math.Sign(scaled.Real) * Math.Pow(10, log10 - exponent);
                notes.Add($"At n = {at}: the leading term is {mantissa.ToString("G10", CultureInfo.InvariantCulture)} × 10^{exponent.ToString(CultureInfo.InvariantCulture)}.");
            }
        }
        var status = analysis.Status switch
        {
            "O-proven" => ApproximationStatus.Numerical,
            "conditional" => ApproximationStatus.Conditional,
            _ => ApproximationStatus.Unverified,
        };
        return Report(CoefficientName, answer!, status, notes);
    }

    private static SymbolicResult Recurrence(FunctionExpression call)
    {
        var coefficients = Entries(call.Arguments[0], "coefficients");
        var n = Variable(call.Arguments[1], "index variable");
        IReadOnlyList<Rational>? initial = null;
        var steps = 200;
        if (call.Arguments.Length >= 3)
        {
            var values = Entries(call.Arguments[2], "initial values");
            var list = new List<Rational>();
            foreach (var v in values)
            {
                if (!Ex.TryRational(v, out var r)) throw new Stop(AccelerationCodes.InvalidArgument, "The initial values must be exact numbers (integers, fractions or decimals).");
                list.Add(r);
            }
            initial = list;
            if (call.Arguments.Length == 4) steps = Count(call.Arguments[3], "number of steps N", 2, RecurrenceAsymptotics.MaximumForwardSteps);
        }
        var analysis = RecurrenceAsymptotics.Analyze(coefficients, n, initial, steps);
        if (analysis.Refusal is { } code && code != AccelerationCodes.UnstableForward) return Refused(RecurrenceName, code, analysis.Message);
        var symbol = Ex.Sym(n);
        ExpressionNode Form(FormalSolution s) => Ex.Mul(Ex.Pow(s.Rho.ToExpression(), symbol), Ex.Pow(symbol, s.Alpha.ToExpression()));
        var answer = Ex.Fn("vector", Form(analysis.Solutions[0]), Form(analysis.Solutions[1]));
        var notes = new List<string>
        {
            $"exact: f₀ = {analysis.F0}, f₁ = {analysis.F1}, g₀ = {analysis.G0}, g₁ = {analysis.G1}, from p₁/p₂ = f₀ + f₁/n + … and p₀/p₂ = g₀ + g₁/n + ….",
            $"exact: the characteristic roots of ρ² + f₀ρ + g₀ = 0 are {analysis.Solutions[0].Rho} ({analysis.Solutions[0].Role}) and {analysis.Solutions[1].Rho} ({analysis.Solutions[1].Role}).",
            $"O-proven: each formal solution is ρⁿn^α(1 + O(1/n)) with α = (f₁ρ + g₁)/(f₀ρ + 2g₀), giving α = {analysis.Solutions[0].Alpha} and {analysis.Solutions[1].Alpha} (Birkhoff and Adams, distinct roots); the constant factor of a particular solution is not determined.",
            analysis.Dominance,
        };
        if (analysis.ForwardUnstable) notes.Add($"{AccelerationCodes.UnstableForward}: {analysis.Message}");
        else notes.Add(analysis.Message);
        return Report(RecurrenceName, answer, ApproximationStatus.Exact, notes);
    }
}
