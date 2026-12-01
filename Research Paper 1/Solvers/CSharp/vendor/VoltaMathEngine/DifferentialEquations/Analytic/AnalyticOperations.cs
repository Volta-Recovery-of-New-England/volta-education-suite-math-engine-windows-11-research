using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// Calculator-facing calls into the analytic theory of linear differential equations and the asymptotic methods built on it. Each call reads its
/// arguments, runs one engine and reports what the engine produced: the answer, how sure it is (the status) and any limit on it, in the notes. A
/// refusal or a blocked run is a failure that names its reason; an undecided result is incomplete and says it is not a claim that no solution
/// exists. Nothing here computes a value the engine did not.
/// </summary>
internal static partial class AnalyticOperations
{
    internal const string SingularPoints = "analytic-singular-points";
    internal const string OrdinarySeries = "analytic-ordinary-series";
    internal const string Frobenius = "analytic-frobenius";
    internal const string Kovacic = "analytic-kovacic";
    internal const string SpecialFunction = "analytic-special-function";
    internal const string SturmLiouville = "analytic-sturm-liouville";
    internal const string Greens = "analytic-greens-function";
    internal const string BoundaryLayer = "analytic-boundary-layer";
    internal const string Wkb = "analytic-wkb";
    internal const string RegularPerturbation = "analytic-regular-perturbation";
    internal const string Lindstedt = "analytic-poincare-lindstedt";
    internal const string MultipleScales = "analytic-multiple-scales";
    internal const string WkbConnect = "analytic-wkb-connection";
    internal const string BohrSommerfeld = "analytic-bohr-sommerfeld";

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (SingularPoints, "Type of each singular point of a y'' + b y' + c y = 0 (ordinary, regular or irregular), with its indicial exponents", (e, _) => Guard(e, SingularPoints, EvaluateSingularPoints)),
        (OrdinarySeries, "Power-series solutions of a y'' + b y' + c y = 0 about an ordinary point, with exact rational coefficients", (e, _) => Guard(e, OrdinarySeries, EvaluateOrdinarySeries)),
        (Frobenius, "Frobenius solutions of a y'' + b y' + c y = 0 at a regular singular point, with the logarithms of the resonant cases", (e, _) => Guard(e, Frobenius, EvaluateFrobenius)),
        (Kovacic, "Kovacic's algorithm: whether a y'' + b y' + c y = 0 has a solution built from exponentials and algebraic functions", (e, _) => Guard(e, Kovacic, EvaluateKovacic)),
        (SpecialFunction, "Whether a y'' + b y' + c y = 0 is a classical special-function equation (hypergeometric, Kummer, Airy, Weber) under a rational change of variable", (e, _) => Guard(e, SpecialFunction, EvaluateSpecialFunction)),
        (SturmLiouville, "Eigenvalue of a regular Sturm-Liouville problem -(p y')' + q y = lambda w y, with its index certified", (e, _) => Guard(e, SturmLiouville, EvaluateSturmLiouville)),
        (Greens, "Green's function of -(p u')' + q u or (p u')' + q u with Dirichlet ends, as its two branches or a value", (e, _) => Guard(e, Greens, EvaluateGreens)),
        (BoundaryLayer, "Leading-order boundary-layer solution of eps y'' + a(x) y' + b(x) y = 0 with values at both ends", (e, _) => Guard(e, BoundaryLayer, EvaluateBoundaryLayer)),
        (Wkb, "WKB expansion of the logarithmic derivative of a solution of eps^2 y'' = Q(x) y away from turning points", (e, _) => Guard(e, Wkb, EvaluateWkb)),
        (RegularPerturbation, "Regular expansion in eps of p2 y'' + p1 y' + p0 y + eps f(y, y') = 0 from starting values, naming any secular growth", (e, _) => Guard(e, RegularPerturbation, EvaluateRegularPerturbation)),
        (Lindstedt, "Poincare-Lindstedt periodic solution and frequency of x'' + x + eps f(x, x') = 0", (e, _) => Guard(e, Lindstedt, EvaluateLindstedt)),
        (MultipleScales, "Slow amplitude and phase equations of x'' + x + eps f(x, x') = 0 by multiple scales, with any limit cycles and their stability", (e, _) => Guard(e, MultipleScales, EvaluateMultipleScales)),
        (WkbConnect, "Connection of WKB solutions of eps^2 y'' = Q(x) y across a simple turning point, with Langer's uniform form", (e, _) => Guard(e, WkbConnect, EvaluateWkbConnection)),
        (BohrSommerfeld, "Bohr-Sommerfeld energy levels of -eps^2 y'' + V y = E y for a quadratic well", (e, _) => Guard(e, BohrSommerfeld, EvaluateBohrSommerfeld)),
    ];

    // ---- shared reading and reporting ------------------------------------------------------------------------------------------------

    /// <summary>A handler must never throw: an engine that rejects its input with an exception is reported as a refusal of that input.</summary>
    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<ExpressionNode, SymbolicResult> handler)
    {
        try { return handler(expression); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or FormatException or KeyNotFoundException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Fail(string operation, string message) => SymbolicResult.Failed(message, operation);

    private static SymbolicResult Answer(string operation, ExpressionNode answer, AmpStatus status, string? formalMeaning, IEnumerable<string> notes)
    {
        var lines = new List<string> { StatusLine(status, formalMeaning) };
        lines.AddRange(notes);
        return SymbolicResult.Evaluated(answer, operation) with { Notes = lines };
    }

    internal static string StatusLine(AmpStatus status, string? formalMeaning = null) => status switch
    {
        AmpStatus.Exact => "Status: exact. Every value is a rational number or a closed form decided in exact arithmetic.",
        AmpStatus.Certified => "Status: certified. The answer rests on a check carried out in exact arithmetic.",
        AmpStatus.OProven => "Status: proven up to the stated order, with an explicit bound.",
        AmpStatus.Estimate => "Status: estimate. The result is not proven.",
        AmpStatus.Numerical => "Status: numerical. This is a floating-point result with an error estimate, not an exact value.",
        _ => "Status: formal. " + (formalMeaning ?? "Nothing was proven."),
    };

    private static string Fmt(Rational value) => value.ToString();

    private static string Show(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    private static string Show(RFunc value, string variable) => Show(ToExpression(value, variable));

    private static ExpressionNode Symbol(string name) => new SymbolExpression(name);

    private static ExpressionNode ToExpression(RFunc value, string variable)
        => value.Den.IsConstant ? value.Num.ToExpression(variable) : Ex.Div(value.Num.ToExpression(variable), value.Den.ToExpression(variable));

    /// <summary>A plain sentence for an engine's coded refusal, with the code kept after it so the reason can be looked up.</summary>
    private static string Plain(string reason)
    {
        var text = reason.Trim();
        var sentence = text switch
        {
            _ when text.Contains("order-outside-cap") => "The order asked for is above what this method carries out.",
            _ when text.Contains("degree-outside-cap") => "A polynomial in the input is of higher degree than this method handles.",
            _ when text.Contains("empty-interval") => "The interval must have its left end below its right end.",
            _ when text.Contains("zero-amplitude") => "The amplitude must not be zero.",
            _ when text.Contains("secular-term-not-removable") => "A shift of the frequency cannot remove the growing term; the oscillation is not conservative at this order.",
            _ when text.Contains("characteristic-roots-not-gaussian-rational") => "The characteristic roots of the linear part are not rational or complex rational numbers.",
            _ when text.Contains("operator-has-no-homogeneous-solutions") => "The linear part must contain y, y' or y''.",
            _ when text.Contains("undecidable-balance") => "The place of the boundary layer cannot be decided from the coefficients.",
            _ when text.Contains("outer-integral") => "The outer solution needs an integral of b/a that has no supported form.",
            _ when text.Contains("no-turning-point") => "Q has no zero in the interval, so there is no turning point to connect across.",
            _ when text.Contains("more-than-one-turning-point") => "Q has more than one zero in the interval; choose an interval around just one of them.",
            _ when text.Contains("higher-order-or-coalescing") => "The zero of Q is not simple, so the simple-turning-point connection does not apply.",
            _ when text.Contains("turning-point") => "A turning point lies in the interval, where the WKB expansion does not hold.",
            _ when text.Contains("potential-is-zero") => "Q must not be zero.",
            _ when text.Contains("internal:") => "The method stopped on an internal consistency check.",
            _ => "This case is outside what the method handles.",
        };
        return text.Length == 0 ? sentence : $"{sentence} ({text})";
    }

    private static SymbolicResult Refused(string operation, string reason) => Fail(operation, $"refused: {Plain(reason)}");

    private static SymbolicResult Blocked(string operation, string reason) => Fail(operation, $"blocked: {reason} No value is reported, because the engine could not confirm one.");

    private static bool TryVariable(ExpressionNode node, string operation, out string name, out SymbolicResult? failure)
    {
        if (node is SymbolExpression symbol) { name = symbol.Name; failure = null; return true; }
        name = "";
        failure = Fail(operation, "The independent variable must be a name such as x.");
        return false;
    }

    private static bool TryRationalValue(ExpressionNode node, string operation, string what, out Rational value, out SymbolicResult? failure)
    {
        if (Ex.TryRational(node, out value)) { failure = null; return true; }
        failure = Fail(operation, $"{what} must be an exact rational number.");
        return false;
    }

    private static bool TryCount(ExpressionNode node, string operation, string what, int min, int max, out int value, out SymbolicResult? failure)
    {
        value = 0;
        if (Ex.TryRational(node, out var r) && r.Denominator.IsOne && r.Numerator >= min && r.Numerator <= max) { value = (int)r.Numerator; failure = null; return true; }
        failure = Fail(operation, $"{what} must be a whole number from {min} to {max}.");
        return false;
    }

    /// <summary>Reads a rational function of the variable with rational coefficients; anything else (another symbol, a function, a power that is not a whole number) is not one.</summary>
    internal static bool TryRationalFunction(ExpressionNode node, string variable, out RFunc value)
    {
        value = RFunc.Zero;
        if (Ex.TryRational(node, out var constant)) { value = RFunc.FromRational(constant); return true; }
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == variable:
                value = RFunc.FromPoly(RPoly.X);
                return true;
            case UnaryExpression { Operator: "-", Operand: var operand } when TryRationalFunction(operand, variable, out var inner):
                value = -inner;
                return Small(value);
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary when TryRationalFunction(binary.Left, variable, out var left) && TryRationalFunction(binary.Right, variable, out var right):
                if (binary.Operator == "/" && right.IsZero) return false;
                value = binary.Operator switch { "+" => left + right, "-" => left - right, "*" => left * right, _ => left / right };
                return Small(value);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var exponent) && exponent.Denominator.IsOne && System.Numerics.BigInteger.Abs(exponent.Numerator) <= 24
                && TryRationalFunction(power.Left, variable, out var baseValue):
            {
                var count = (int)System.Numerics.BigInteger.Abs(exponent.Numerator);
                var result = RFunc.One;
                for (var i = 0; i < count; i++) { result *= baseValue; if (!Small(result)) return false; }
                if (exponent.Numerator.Sign < 0)
                {
                    if (result.IsZero) return false;
                    result = RFunc.One / result;
                }
                value = result;
                return true;
            }
            default:
                return false;
        }

        static bool Small(RFunc f) => f.Num.Degree <= 96 && f.Den.Degree <= 96;
    }

    private static bool TryCoefficient(ExpressionNode node, string variable, string operation, string name, out RFunc value, out SymbolicResult? failure)
    {
        if (TryRationalFunction(node, variable, out value)) { failure = null; return true; }
        failure = Fail(operation, $"The coefficient {name} must be a rational function of {variable} with rational coefficients, such as x^2-1 or 1/(x+1).");
        return false;
    }

    /// <summary>Reads the equation a y'' + b y' + c y = 0 from the first four arguments: the three coefficients and the variable.</summary>
    private static bool TryEquation(FunctionExpression call, string operation, out LinearOde ode, out string variable, out SymbolicResult? failure)
    {
        ode = null!;
        if (!TryVariable(call.Arguments[3], operation, out variable, out failure)) return false;
        if (!TryCoefficient(call.Arguments[0], variable, operation, "a of y''", out var a, out failure)) return false;
        if (!TryCoefficient(call.Arguments[1], variable, operation, "b of y'", out var b, out failure)) return false;
        if (!TryCoefficient(call.Arguments[2], variable, operation, "c of y", out var c, out failure)) return false;
        if (a.IsZero)
        {
            failure = Fail(operation, "The coefficient of y'' is zero, so the equation is not second order.");
            return false;
        }
        ode = new LinearOde([c, b, a]);
        failure = null;
        return true;
    }

    private static bool IsInfinity(ExpressionNode node) => node is SymbolExpression { Name: var name } && name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞";

    /// <summary>The polynomial in a placeholder variable, rewritten in the node that stands for the local variable.</summary>
    private static ExpressionNode Series(IReadOnlyList<Rational> coefficients, ExpressionNode local)
    {
        var polynomial = new RPoly(coefficients).ToExpression("u_");
        return ReferenceEquals(local, null) ? polynomial : Ex.Substitute(polynomial, "u_", local);
    }

    private static string Where(SingularLocation location, string variable)
        => location.AtInfinity ? $"{variable} = infinity" : location.Point is { } point ? $"{variable} = {Fmt(point)}" : $"the roots of {Show(location.MinimalPolynomial!.ToExpression(variable))}";

    private static string KindWords(SingularPointKind kind) => kind switch
    {
        SingularPointKind.Ordinary => "ordinary point",
        SingularPointKind.RegularSingular => "regular singular point",
        _ => "irregular singular point",
    };

    private static string ExponentsText(IEnumerable<IndicialExponent> exponents)
        => string.Join(", ", exponents.Select(e => e.Multiplicity == 1 ? Fmt(e.Value) : $"{Fmt(e.Value)} (twice or more: multiplicity {e.Multiplicity})"));

    // ---- singular points ---------------------------------------------------------------------------------------------------------------

    // odesingular(a, b, c, x) or odesingular(a, b, c, x, x0) with x0 a rational number or inf
    private static SymbolicResult EvaluateSingularPoints(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "odesingular", SingularPoints, 4, 5, out var call, out var failure)) return failure!;
        if (!TryEquation(call, SingularPoints, out var ode, out var x, out failure)) return failure!;

        IReadOnlyList<SingularPointClassification> points;
        var single = call.Arguments.Length == 5;
        if (!single) points = SingularPointClassifier.All(ode);
        else if (IsInfinity(call.Arguments[4])) points = [SingularPointClassifier.AtInfinity(ode)];
        else if (Ex.TryRational(call.Arguments[4], out var x0)) points = [SingularPointClassifier.AtPoint(ode, x0)];
        else return Fail(SingularPoints, "The point must be an exact rational number or inf.");

        var notes = new List<string>();
        foreach (var point in points)
        {
            var line = $"At {Where(point.Location, x)}: {KindWords(point.Kind)}.";
            if (point.Kind == SingularPointKind.IrregularSingular && point.PoincareRank is { } rank) line += $" Poincare rank {Fmt(rank)}.";
            notes.Add(line);
            if (!point.Exponents.IsDefaultOrEmpty)
                notes.Add($"  Indicial exponents{(point.Location.AtInfinity ? " in 1/" + x + ", so a solution behaves like " + x + " to minus the exponent" : "")}: {ExponentsText(point.Exponents)}.");
            if (!point.NonrationalExponentFactors.IsDefaultOrEmpty)
                notes.Add("  Other exponents are roots of " + string.Join(" and ", point.NonrationalExponentFactors.Select(f => Show(f.ToExpression("r")) + " = 0")) + ".");
            if (point.LogarithmPossible) notes.Add("  A logarithm may appear in a solution there.");
            if (point.Diagnostic is { Length: > 0 } diagnostic) notes.Add("  " + diagnostic);
        }
        if (!single && points.Count > 1)
        {
            var fuchs = SingularPointClassifier.CheckFuchsRelation(ode, points);
            if (fuchs.Applicable)
                notes.Add(fuchs.Holds
                    ? $"Fuchs's relation holds: the exponents of all {fuchs.PointCount} points add up to {Fmt(fuchs.ExponentSum)}."
                    : $"Fuchs's relation does not hold: the exponents add up to {Fmt(fuchs.ExponentSum)}, not {Fmt(fuchs.Expected)}. This disagrees with theory and is worth reporting.");
        }

        var status = AmpStatusRules.Weakest([.. points.Select(static p => p.Status)]);
        ExpressionNode answer = single
            ? Symbol(Token(points[0].Kind))
            : Ex.Fn("vector", [.. points.Select(p => (ExpressionNode)new BinaryExpression("=", LocationExpression(p.Location, x), Symbol(Token(p.Kind))))]);
        return Answer(SingularPoints, answer, status, null, notes);
    }

    private static string Token(SingularPointKind kind) => kind switch
    {
        SingularPointKind.Ordinary => "ordinary",
        SingularPointKind.RegularSingular => "regular_singular",
        _ => "irregular_singular",
    };

    private static ExpressionNode LocationExpression(SingularLocation location, string x)
        => location.AtInfinity ? Symbol("infinity") : location.Point is { } point ? Ex.Rat(point) : Ex.Fn("roots", location.MinimalPolynomial!.ToExpression(x));

    // ---- ordinary-point series ---------------------------------------------------------------------------------------------------------

    // odeseries(a, b, c, x, x0, n) or odeseries(a, b, c, x, x0, n, y0, v0)
    private static SymbolicResult EvaluateOrdinarySeries(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "odeseries", OrdinarySeries, 6, 8, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 7) return Fail(OrdinarySeries, "Initial values need both the value and the slope: odeseries(a, b, c, x, x0, n, y0, v0).");
        if (!TryEquation(call, OrdinarySeries, out var ode, out var x, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[4], OrdinarySeries, "The center", out var center, out failure)) return failure!;
        if (!TryCount(call.Arguments[5], OrdinarySeries, "The degree n", 2, 100, out var degree, out failure)) return failure!;

        var result = OrdinaryPointSeries.Solve(ode, center, degree);
        if (!result.Succeeded) return Refused(OrdinarySeries, result.Refusal ?? "The series was not built.");

        var local = center == Rational.Zero ? Symbol(x) : Ex.Sub(Symbol(x), Ex.Rat(center));
        var notes = new List<string>();
        ExpressionNode answer;
        if (call.Arguments.Length == 8)
        {
            if (!TryRationalValue(call.Arguments[6], OrdinarySeries, "The initial value", out var y0, out failure)) return failure!;
            if (!TryRationalValue(call.Arguments[7], OrdinarySeries, "The initial slope", out var v0, out failure)) return failure!;
            answer = Series(OrdinaryPointSeries.WithInitialCoefficients(result, [y0, v0]), local);
            notes.Add($"The solution with y({Fmt(center)}) = {Fmt(y0)} and y'({Fmt(center)}) = {Fmt(v0)}, as a polynomial through degree {degree}.");
        }
        else
        {
            answer = Ex.Fn("vector", [.. result.Basis.Select(basis => Series(basis, local))]);
            notes.Add($"Two solutions, as polynomials through degree {degree}: the first has y({Fmt(center)}) = 1 and y' = 0 there, the second has y = 0 and y'({Fmt(center)}) = 1.");
        }
        notes.Add($"These are truncations: the terms of degree above {degree} are not zero, they are left out. The coefficients are exact fractions.");
        notes.Add(result.RadiusLowerBound is { } radius
            ? $"The series converge at least for |{x} - {Fmt(center)}| < {Fmt(radius)}, the distance to the nearest singular point or a smaller guaranteed bound."
            : "The equation has no finite singular point, so the series converge for every " + x + ".");
        notes.Add(result.ResidualVerified
            ? "Each series was put back into the equation and the terms through the truncation degree cancel exactly."
            : "The series could not be confirmed against the equation.");
        return Answer(OrdinarySeries, answer, result.ResidualVerified ? result.Status : AmpStatus.Formal, "The series was not confirmed against the equation.", notes);
    }

    // ---- Frobenius ---------------------------------------------------------------------------------------------------------------------

    // frobenius(a, b, c, x, x0, n) with x0 a rational number or inf
    private static SymbolicResult EvaluateFrobenius(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "frobenius", Frobenius, 6, 6, out var call, out var failure)) return failure!;
        if (!TryEquation(call, Frobenius, out var ode, out var x, out failure)) return failure!;
        if (!TryCount(call.Arguments[5], Frobenius, "The degree n", 1, 60, out var degree, out failure)) return failure!;

        FrobeniusResult result;
        ExpressionNode local;
        string localName;
        if (IsInfinity(call.Arguments[4]))
        {
            result = FrobeniusMethod.AtInfinity(ode, degree);
            local = Ex.Pow(Symbol(x), -1);
            localName = $"u = 1/{x}";
        }
        else if (Ex.TryRational(call.Arguments[4], out var x0))
        {
            result = FrobeniusMethod.AtPoint(ode, x0, degree);
            local = x0 == Rational.Zero ? Symbol(x) : Ex.Sub(Symbol(x), Ex.Rat(x0));
            localName = $"u = {Show(local)}";
        }
        else return Fail(Frobenius, "The point must be an exact rational number or inf.");
        if (!result.Succeeded) return Refused(Frobenius, result.Refusal ?? "The solutions were not built.");

        var solutions = new List<ExpressionNode>();
        foreach (var solution in result.Solutions)
        {
            ExpressionNode? sum = null;
            for (var power = 0; power < solution.Coefficients.Length; power++)
            {
                var part = Series(solution.Coefficients[power], local);
                if (Ex.IsZero(part)) continue;
                var term = power == 0 ? part : Ex.Mul(Ex.Pow(Ex.Fn("ln", local), power), part);
                sum = sum is null ? term : Ex.Add(sum, term);
            }
            sum ??= Ex.Int(0);
            solutions.Add(solution.BaseExponent == Rational.Zero ? sum : Ex.Mul(Ex.Pow(local, Ex.Rat(solution.BaseExponent)), sum));
        }

        var notes = new List<string>
        {
            $"Local variable {localName}. Indicial exponents: {ExponentsText(result.Exponents)}.",
            $"Each solution is a truncation through degree {degree} in u; the terms of higher degree are not zero, they are left out. The coefficients are exact fractions.",
        };
        if (result.AnyLogarithm) notes.Add("At least one solution contains ln(u): the exponents differ by a whole number or repeat, and the logarithm is needed for two independent solutions.");
        notes.Add(result.ResidualVerified
            ? "The solutions were put back into the equation and the terms through the truncation degree cancel exactly."
            : "The solutions could not be confirmed against the equation.");
        return Answer(Frobenius, Ex.Fn("vector", [.. solutions]), result.ResidualVerified ? result.Status : AmpStatus.Formal, "The solutions were not confirmed against the equation.", notes);
    }

    // ---- Kovacic -----------------------------------------------------------------------------------------------------------------------

    // kovacic(a, b, c, x)
    private static SymbolicResult EvaluateKovacic(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "kovacic", Kovacic, 4, 4, out var call, out var failure)) return failure!;
        if (!TryEquation(call, Kovacic, out var ode, out var x, out failure)) return failure!;

        var result = KovacicAlgorithm.Solve(ode);
        var half = RFunc.FromRational(new Rational(1, 2));
        var f = ode.Normalized().P(1);
        switch (result.Outcome)
        {
            case KovacicOutcome.LiouvillianCaseOne when result is { Theta: { } theta, Polynomial: { } polynomial }:
            {
                var omega = theta + new RFunc(polynomial.Derivative(), polynomial) - f * half;
                return Answer(Kovacic, ToExpression(omega, x), result.Status, null,
                [
                    $"The answer is w = y'/y for a solution y: a solution of the equation is y = exp(integral of w dx). It is an exponential of a rational function's integral and is not integrated here.",
                    result.Verified ? "Checked: w satisfies the Riccati equation w' + w^2 + (b/a) w + c/a = 0 exactly." : "w was not confirmed against the Riccati equation.",
                ]);
            }
            case KovacicOutcome.LiouvillianCaseTwo when result is { Phi: { } phi, Discriminant: { } discriminant }:
            {
                var rationalPart = ToExpression(phi * half - f * half, x);
                ExpressionNode root = result is { ConjugateRadicand: { } k, ConjugateRoot: { } t }
                    ? Ex.Mul(Ex.Fn("sqrt", Ex.Rat(k)), ToExpression(t, x))
                    : Ex.Fn("sqrt", ToExpression(discriminant, x));
                var omega = Ex.Add(rationalPart, Ex.Div(root, Ex.Int(2)));
                return Answer(Kovacic, omega, result.Status, null,
                [
                    "The answer is w = y'/y for a solution y: y = exp(integral of w dx). Here w contains a square root, so y is algebraic of degree two over the rational functions before the exponential. It is not integrated here.",
                    "Taking the square root with the opposite sign gives w for a second solution.",
                    result.Verified ? "Checked: the discriminant relation S' = -2 phi S that makes w solve the Riccati equation holds exactly." : "w was not confirmed against the Riccati equation.",
                ]);
            }
            case KovacicOutcome.LiouvillianCaseThree when result.CaseThreeCoefficients is { } reduced:
            {
                var unknown = x == "w" ? "u" : "w";
                var shifted = KovacicCaseThreeShift(reduced, f * half);
                var top = shifted[^1].Lead;
                shifted = [.. shifted.Select(c => c.Scale(Rational.One / top))];
                ExpressionNode? polynomial = null;
                for (var i = shifted.Length - 1; i >= 0; i--)
                {
                    if (shifted[i].IsZero) continue;
                    var power = i == 0 ? null : i == 1 ? Ex.Sym(unknown) : Ex.Pow(Ex.Sym(unknown), Ex.Int(i));
                    var coefficient = shifted[i].ToExpression(x);
                    var term = power is null ? coefficient : shifted[i].IsConstant && shifted[i][0] == Rational.One ? power : Ex.Mul(coefficient, power);
                    polynomial = polynomial is null ? term : Ex.Add(polynomial, term);
                }
                var group = result.CaseThreeDegree switch { 4 => "tetrahedral", 6 => "octahedral", _ => "icosahedral" };
                var origin = result.CaseThreeGroupKnown
                    ? $"Cases one and two found nothing; this is the third case of Kovacic's algorithm, which belongs to a finite {group} group."
                    : "This comes from the third case of Kovacic's algorithm. Some poles are conjugate, so case two could not be searched completely and the group of the equation is not identified; the polynomial stands because it is checked exactly.";
                return Answer(Kovacic, polynomial ?? Ex.Int(0), result.Status, null,
                [
                    $"The answer is a polynomial in {unknown} of degree {result.CaseThreeDegree}. Each of its roots {unknown} = y'/y gives a solution y = exp(integral of {unknown} dx), so y is algebraic over the rational functions before the exponential. Its coefficients are polynomials in {x}, with the denominators cleared. The roots are not solved for and nothing is integrated here.",
                    origin,
                    result.Verified ? $"Checked: setting {unknown}' = -{unknown}^2 - (b/a) {unknown} - c/a in the derivative of the polynomial leaves a multiple of the polynomial, exactly, so every root satisfies the Riccati equation." : $"{unknown} was not confirmed against the Riccati equation.",
                ]);
            }
            case KovacicOutcome.NoLiouvillianSolution:
                return Answer(Kovacic, Symbol("no_liouvillian_solution"), result.Status, null,
                [
                    "No solution of the equation is built from exponentials, algebraic functions and integrals of them (a Liouvillian solution).",
                    result.Reason is { Length: > 0 } reason ? reason : "Every case of Kovacic's algorithm was ruled out.",
                ]);
            case KovacicOutcome.CaseThreeUndetermined:
            {
                var message = "undecided: the algorithm's third case could not be settled here. This is not a claim that no Liouvillian solution exists.";
                return SymbolicResult.Incomplete(Symbol("undecided"), message, Kovacic) with
                {
                    Notes = [message, "Cases one and two found nothing and the necessary conditions of case three hold, but its search went past the resource profile. " + (result.Reason ?? "")],
                };
            }
            default:
                return Refused(Kovacic, result.Reason ?? "Kovacic's algorithm does not cover this input.");
        }
    }

    /// <summary>
    /// The case-three polynomial Σ a_i·ω^i rewritten for u = ω − h with h = H/K: the coefficients in Q[x] of K^n·Σ a_i·(u + H/K)^i
    /// = Σ a_i·(K·u + H)^i·K^(n − i), which has the same roots in u. Horner's rule keeps every step in Q[x].
    /// </summary>
    internal static RPoly[] KovacicCaseThreeShift(IReadOnlyList<RPoly> a, RFunc h)
    {
        var n = a.Count - 1;
        var result = Enumerable.Repeat(RPoly.Zero, n + 1).ToArray();
        var kPower = RPoly.One;
        var powers = new RPoly[n + 1];
        for (var i = 0; i <= n; i++) { powers[i] = kPower; kPower = kPower.Mul(h.Den); }
        // R ← R·(K·u + H) + a_i·K^(n − i), from the top coefficient down.
        for (var i = n; i >= 0; i--)
        {
            for (var j = n; j >= 1; j--) result[j] = result[j - 1].Mul(h.Den).Add(result[j].Mul(h.Num));
            result[0] = result[0].Mul(h.Num).Add(a[i].Mul(powers[n - i]));
        }
        return result;
    }

    // ---- special-function recognition -----------------------------------------------------------------------------------------------

    // oderecognize(a, b, c, x) or oderecognize(a, b, c, x, x0): the family and its solutions, and with x0 the values of the solutions there
    private static SymbolicResult EvaluateSpecialFunction(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "oderecognize", SpecialFunction, 4, 5, out var call, out var failure)) return failure!;
        if (!TryEquation(call, SpecialFunction, out var ode, out var x, out failure)) return failure!;

        var result = SpecialFunctionRecognizer.Recognize(ode);
        if (result.Family == SpecialFunctionFamily.None)
        {
            var message = $"not recognized: {result.Reason ?? "no family matched"}. This is not a claim that the equation is not a special-function equation; only exact matches with rational parameters are reported.";
            return SymbolicResult.Incomplete(Symbol("not_recognized"), message, SpecialFunction) with { Notes = [message] };
        }
        var (token, description) = result.Family switch
        {
            SpecialFunctionFamily.GaussHypergeometric => ("gauss_hypergeometric", "the Gauss hypergeometric equation, after a Mobius change of variable and a power-law factor"),
            SpecialFunctionFamily.ConfluentHypergeometric => ("confluent_hypergeometric", "Kummer's confluent hypergeometric equation, after an affine or inverse change of variable, an exponential-power factor and a scaling"),
            SpecialFunctionFamily.ConfluentBesselType => ("bessel_type", "the degenerate confluent case x w'' + c w' + d w = 0, solved by Bessel functions of 2 sqrt(d x)"),
            SpecialFunctionFamily.Airy => ("airy", "the Airy equation w'' = (q x + p) w, solved by Airy functions"),
            _ => ("parabolic_cylinder", "the parabolic-cylinder (Weber) equation"),
        };
        var notes = new List<string> { $"The equation is {description}." };
        var parameters = result.Parameters.Where(static p => p.Key != SpecialFunctionRecognizer.GaugeCleanedParameter).ToList();
        if (parameters.Count > 0) notes.Add("Parameters: " + string.Join(", ", parameters.Select(p => $"{p.Key} = {Fmt(p.Value)}")) + ".");
        if (result.Substitution is { } substitution) notes.Add($"After the change of variable t = {Show(substitution, x)}.");
        if (result.Parameters.Any(static p => p.Key == SpecialFunctionRecognizer.GaugeCleanedParameter))
            notes.Add("It was recognized on an equivalent form with the gauge factor removed, so the parameters describe that form.");
        if (result.PolynomialSolution) notes.Add("Some choice of exponents gives a polynomial solution (times a prefactor).");
        notes.Add(result.Verified ? "Checked: the equation was mapped to the canonical one and the two operators compared exactly." : "The match was not confirmed by an exact comparison.");
        var status = result.Verified ? result.Status : AmpStatus.Formal;
        var system = SpecialFunctionSolutions.Build(result);
        if (system is null) return Answer(SpecialFunction, Symbol(token), status, "The match was not confirmed.", notes);
        notes.AddRange(system.Notes);
        for (var i = 0; i < system.Solutions.Length; i++)
            notes.Add($"Solution {i + 1}: {system.Solutions[i].Formula} ({system.Solutions[i].Source}).");
        if (system.MissingSolution is { } missing)
            notes.Add(system.Solutions.Length == 0 ? $"No solution is given: {missing}" : $"Second solution not given: {missing}");
        if (system.IsFundamental) notes.Add($"The two solutions are independent: their Wronskian is {system.WronskianSource}.");
        notes.Add("The values of the solutions are floating point, from the hypergeometric, Airy and Bessel routines; the match above is exact.");
        if (call.Arguments.Length < 5) return Answer(SpecialFunction, Symbol(token), status, "The match was not confirmed.", notes);

        if (!SpecialFunctions.Continuation.ContinuationOperations.TryComplex(call.Arguments[4], out var point))
            return Fail(SpecialFunction, "The point must be a number, or vector(re, im) for a complex one.");
        var values = new List<ExpressionNode>();
        for (var i = 0; i < system.Solutions.Length; i++)
        {
            var value = system.Solutions[i].At(point);
            if (value.Refused) { notes.Add($"Solution {i + 1} has no value at this point: {value.Refusal}"); continue; }
            values.Add(SpecialFunctions.Continuation.ContinuationOperations.ComplexNode(value.Value, System.Numerics.Complex.Abs(value.Value)));
        }
        if (values.Count == 0) return Fail(SpecialFunction, "refused: no solution could be valued at this point. " + string.Join(" ", notes.Where(static n => n.Contains("has no value at this point"))));
        notes.Add("The values are listed in the order of the solutions above.");
        return Answer(SpecialFunction, new FunctionExpression("vector", [.. values]), AmpStatus.Numerical, null, notes);
    }
}
