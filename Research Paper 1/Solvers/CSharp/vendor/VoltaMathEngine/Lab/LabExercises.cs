using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.NumericalMethods;
using System.Globalization;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

public enum LabExerciseKind { Solve, Evaluate, Compute }

public enum LabAnswerShape { Any, Integer }

/// <summary>One number slot in a template. A slot flagged NonZero never takes the value zero.</summary>
public sealed record LabSlot(string Name, int Min, int Max, bool NonZero = false);

/// <summary>
/// Authored structure for a family of exercises: a pattern with {slots}, the prompt wording and the kind of answer it expects.
/// A template never holds an answer. Adding one is a data change, so the generator needs no edit.
/// </summary>
public sealed record LabExerciseTemplate(string Id, string Topic, string Title, int Difficulty, LabExerciseKind Kind, string Pattern, string Prompt, IReadOnlyList<LabSlot> Slots, LabAnswerShape AnswerShape = LabAnswerShape.Any);

/// <summary>Templates grouped by topic and difficulty. Registering a template needs no change to the generator.</summary>
public sealed class LabExerciseTemplateLibrary
{
    private readonly List<LabExerciseTemplate> _templates = [];

    public LabExerciseTemplateLibrary(bool includeBuiltIn = true)
    {
        if (!includeBuiltIn) return;
        foreach (var template in BuiltIn) _templates.Add(template);
    }

    public IReadOnlyList<LabExerciseTemplate> Templates => _templates;

    public IReadOnlyList<string> Topics => _templates.Select(template => template.Topic).Distinct(StringComparer.OrdinalIgnoreCase).OrderBy(topic => topic, StringComparer.CurrentCultureIgnoreCase).ToList();

    private static readonly string[] StandardTopicNames = ["Arithmetic", "Linear equations", "Quadratic equations"];

    /// <summary>The topics offered to everyone: algebra and below. Anything above that is reached only through a syllabus the person imports.</summary>
    public IReadOnlyList<string> StandardTopics => Topics.Where(topic => StandardTopicNames.Contains(topic, StringComparer.OrdinalIgnoreCase)).ToList();

    public bool Register(LabExerciseTemplate template)
    {
        ArgumentNullException.ThrowIfNull(template);
        if (string.IsNullOrWhiteSpace(template.Id) || template.Difficulty is < 1 or > 5 || _templates.Any(existing => existing.Id == template.Id)) return false;
        if (template.Slots.Any(slot => slot.Min > slot.Max || !template.Pattern.Contains('{' + slot.Name + '}', StringComparison.Ordinal))) return false;
        _templates.Add(template);
        return true;
    }

    public LabExerciseTemplate? Find(string id) => _templates.FirstOrDefault(template => template.Id == id);

    public IReadOnlyList<LabExerciseTemplate> For(string? topic = null, int? difficulty = null)
        => _templates.Where(template => (string.IsNullOrWhiteSpace(topic) || string.Equals(template.Topic, topic, StringComparison.OrdinalIgnoreCase)) && (difficulty is null || template.Difficulty == difficulty)).ToList();

    private static IReadOnlyList<LabExerciseTemplate> BuiltIn { get; } =
    [
        new("linear-1", "Linear equations", "One step and one constant", 1, LabExerciseKind.Solve, "{a}x+{b}={c}", "Solve for x: {expr}",
            [new("a", 2, 9, true), new("b", 1, 9), new("c", 10, 60)], LabAnswerShape.Integer),
        new("linear-2", "Linear equations", "Variables on both sides", 2, LabExerciseKind.Solve, "{a}x-{b}={c}x+{d}", "Solve for x: {expr}",
            [new("a", 4, 12, true), new("b", 1, 9), new("c", 1, 3, true), new("d", 1, 12)], LabAnswerShape.Integer),
        new("linear-3", "Linear equations", "Fractional answers allowed", 3, LabExerciseKind.Solve, "{a}x+{b}={c}", "Solve for x: {expr}",
            [new("a", 2, 12, true), new("b", 1, 15), new("c", 16, 80)]),
        new("quadratic-1", "Quadratic equations", "Whole number roots", 3, LabExerciseKind.Solve, "x^2-{b}x+{c}=0", "Solve for x: {expr}",
            [new("b", 3, 12, true), new("c", 2, 36, true)], LabAnswerShape.Integer),
        new("quadratic-2", "Quadratic equations", "Any leading coefficient", 4, LabExerciseKind.Solve, "{a}x^2+{b}x-{c}=0", "Solve for x: {expr}",
            [new("a", 1, 5, true), new("b", 1, 9), new("c", 1, 12, true)]),
        new("arithmetic-1", "Arithmetic", "Order of operations", 1, LabExerciseKind.Evaluate, "{a}+{b}*{c}", "Evaluate: {expr}",
            [new("a", 1, 12), new("b", 2, 9), new("c", 2, 9)], LabAnswerShape.Integer),
        new("arithmetic-2", "Arithmetic", "Brackets and powers", 2, LabExerciseKind.Evaluate, "({a}+{b})^2-{c}", "Evaluate: {expr}",
            [new("a", 1, 9), new("b", 1, 9), new("c", 1, 20)], LabAnswerShape.Integer),
        new("arithmetic-3", "Arithmetic", "Adding fractions", 3, LabExerciseKind.Evaluate, "{a}/{b}+{c}/{d}", "Evaluate: {expr}",
            [new("a", 1, 9), new("b", 2, 9, true), new("c", 1, 9), new("d", 2, 9, true)]),
        new("calculus-1", "Calculus (one variable)", "Derivative of a power", 2, LabExerciseKind.Compute, "diff({a}x^{n},x)", "Differentiate with respect to x: {expr}",
            [new("a", 2, 9, true), new("n", 2, 6)]),
        new("calculus-2", "Calculus (one variable)", "Derivative of several terms", 3, LabExerciseKind.Compute, "diff({a}x^3+{b}x^2+{c}x,x)", "Differentiate with respect to x: {expr}",
            [new("a", 1, 6, true), new("b", 1, 9, true), new("c", 1, 9, true)]),
        new("calculus-3", "Calculus (one variable)", "Product rule", 4, LabExerciseKind.Compute, "diff(x^{n}*sin({a}x),x)", "Differentiate with respect to x: {expr}",
            [new("n", 2, 4), new("a", 2, 5, true)]),
        new("calculus-4", "Calculus (one variable)", "A limit at a point", 3, LabExerciseKind.Compute, "limit((x^2-{a}^2)/(x-{a}),x,{a})", "Find the limit: {expr}",
            [new("a", 1, 9, true)], LabAnswerShape.Integer),
        new("calculus-5", "Calculus (one variable)", "A definite integral", 3, LabExerciseKind.Compute, "integral({a}x^2,x,0,{b})", "Find the value of this definite integral: {expr}",
            [new("a", 1, 6, true), new("b", 1, 5, true)]),
        new("ode-1", "Differential equations", "A rate that depends on time", 3, LabExerciseKind.Compute, "odesolve({a}*t,t,y,0,{b},{c})", "Solve y' = {a}t with y(0) = {b}. Find y({c}).",
            [new("a", 1, 8, true), new("b", 1, 9), new("c", 1, 4, true)]),
        new("ode-2", "Differential equations", "Exponential growth", 4, LabExerciseKind.Compute, "odesolve({a}*y,t,y,0,{b},1)", "Solve y' = {a}y with y(0) = {b}. Find y(1) to 3 decimal places.",
            [new("a", 1, 3, true), new("b", 1, 5, true)]),
        new("ode-3", "Differential equations", "Exponential decay", 4, LabExerciseKind.Compute, "odesolve(-{a}*y,t,y,0,{b},{c})", "Solve y' = -{a}y with y(0) = {b}. Find y({c}) to 3 decimal places.",
            [new("a", 1, 3, true), new("b", 1, 9, true), new("c", 1, 2, true)]),
        new("ode-4", "Differential equations", "A linear equation with a forcing term", 5, LabExerciseKind.Compute, "odesolve(y+{a}*t,t,y,0,{b},1)", "Solve y' = y + {a}t with y(0) = {b}. Find y(1) to 3 decimal places.",
            [new("a", 1, 4, true), new("b", 1, 5, true)]),
        new("numerical-1", "Numerical methods", "Newton's method", 3, LabExerciseKind.Compute, "newton(x^2-{a},{s})", "Newton's method on f(x) = x^2 - {a}, started at x = {s}, settles on a root. Give it to 3 decimal places.",
            [new("a", 2, 30, true), new("s", 3, 8, true)]),
        new("numerical-2", "Numerical methods", "Bisection", 3, LabExerciseKind.Compute, "bisection(x^3-{a},0,4)", "Bisection on f(x) = x^3 - {a} between 0 and 4 settles on the root. Give it to 3 decimal places.",
            [new("a", 2, 60, true)]),
        new("numerical-3", "Numerical methods", "The secant method", 4, LabExerciseKind.Compute, "secant(x^2-{a},{s},{t})", "The secant method on f(x) = x^2 - {a}, started at x = {s} and x = {t}, settles on a root. Give it to 3 decimal places.",
            [new("a", 2, 30, true), new("s", 3, 5, true), new("t", 6, 8, true)]),
        new("numerical-4", "Numerical methods", "The trapezoid rule", 3, LabExerciseKind.Compute, "trapezoid(x^2+{a},0,{b},{n})", "Use the trapezoid rule with {n} strips to estimate the integral of x^2 + {a} from 0 to {b}. Give it to 3 decimal places.",
            [new("a", 1, 5, true), new("b", 2, 6, true), new("n", 2, 8, true)]),
        new("numerical-5", "Numerical methods", "Simpson's rule", 4, LabExerciseKind.Compute, "simpson(x^3+{a}*x,0,{b},4)", "Use Simpson's rule with 4 strips to estimate the integral of x^3 + {a}x from 0 to {b}. Give it to 3 decimal places.",
            [new("a", 1, 5, true), new("b", 2, 6, true)]),
        new("multivariable-1", "Calculus (several variables)", "Partial derivative in x", 3, LabExerciseKind.Compute, "diff({a}x^2*y+{b}y,x)", "Find the partial derivative with respect to x: {expr}",
            [new("a", 2, 9, true), new("b", 1, 9, true)]),
        new("multivariable-2", "Calculus (several variables)", "Partial derivative in y", 4, LabExerciseKind.Compute, "diff({a}x*y^{n}+x^2,y)", "Find the partial derivative with respect to y: {expr}",
            [new("a", 2, 9, true), new("n", 2, 4)]),
        new("linear-algebra-1", "Linear algebra", "Trace of a matrix", 1, LabExerciseKind.Compute, "trace([[{a},{b}],[{c},{d}]])", "Find the trace: {expr}",
            [new("a", 1, 9), new("b", 1, 9), new("c", 1, 9), new("d", 1, 9)], LabAnswerShape.Integer),
        new("linear-algebra-2", "Linear algebra", "Determinant of a 2 by 2 matrix", 2, LabExerciseKind.Compute, "det([[{a},{b}],[{c},{d}]])", "Find the determinant: {expr}",
            [new("a", -9, 9, true), new("b", -9, 9, true), new("c", -9, 9, true), new("d", -9, 9, true)], LabAnswerShape.Integer),
        new("linear-algebra-3", "Linear algebra", "Determinant of a 3 by 3 matrix", 4, LabExerciseKind.Compute, "det([[{a},{b},{c}],[{d},{e},{f}],[{g},{h},{i}]])", "Find the determinant: {expr}",
            [new("a", 1, 5), new("b", 0, 5), new("c", 0, 5), new("d", 0, 5), new("e", 1, 5), new("f", 0, 5), new("g", 0, 5), new("h", 0, 5), new("i", 1, 5)], LabAnswerShape.Integer),
        new("complex-1", "Complex numbers", "Modulus of a complex number", 2, LabExerciseKind.Compute, "abs({a}+{b}i)", "Find the modulus: {expr}",
            [new("a", 1, 9, true), new("b", 1, 9, true)]),
        new("complex-2", "Complex numbers", "Real part of a product", 3, LabExerciseKind.Compute, "re(({a}+{b}i)*({c}+{d}i))", "Find the real part: {expr}",
            [new("a", 1, 9, true), new("b", 1, 9, true), new("c", 1, 9, true), new("d", 1, 9, true)], LabAnswerShape.Integer)
    ];
}

/// <summary>A stable generator, so the same seed gives the same values on any machine and in any run.</summary>
public sealed class LabSeededRandom
{
    private ulong _state;

    public LabSeededRandom(long seed) => _state = (ulong)seed + 0x9E3779B97F4A7C15UL;

    public int Next(int minInclusive, int maxInclusive)
    {
        if (maxInclusive <= minInclusive) return minInclusive;
        _state += 0x9E3779B97F4A7C15UL;
        var z = _state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
        z ^= z >> 31;
        return minInclusive + (int)(z % (ulong)((long)maxInclusive - minInclusive + 1));
    }
}

/// <summary>Chooses the values for a template. Randomness touches only inputs; it avoids repeating a value set within one run.</summary>
public sealed class LabParameterRandomizer
{
    private readonly LabSeededRandom _random;
    private readonly HashSet<string> _used = new(StringComparer.Ordinal);

    public LabParameterRandomizer(long seed)
    {
        Seed = seed;
        _random = new(seed);
    }

    public long Seed { get; }

    public IReadOnlyDictionary<string, double> Next(LabExerciseTemplate template, int attempts = 30)
    {
        ArgumentNullException.ThrowIfNull(template);
        Dictionary<string, double> values = [];
        for (var attempt = 0; attempt < attempts; attempt++)
        {
            values = Draw(template);
            var key = template.Id + "|" + string.Join(",", values.OrderBy(pair => pair.Key, StringComparer.Ordinal).Select(pair => pair.Value.ToString(CultureInfo.InvariantCulture)));
            if (_used.Add(key)) return values;
        }

        return values;
    }

    private Dictionary<string, double> Draw(LabExerciseTemplate template)
    {
        Dictionary<string, double> values = [];
        foreach (var slot in template.Slots)
        {
            var value = _random.Next(slot.Min, slot.Max);
            for (var guard = 0; slot.NonZero && value == 0 && guard < 20; guard++) value = _random.Next(slot.Min, slot.Max);
            values[slot.Name] = slot.NonZero && value == 0 ? 1 : value;
        }

        return values;
    }
}

/// <summary>An exercise that has been built but not yet checked. It carries the values and seed so it can be rebuilt exactly.</summary>
public sealed record LabExercise(string Id, string TemplateId, string Topic, int Difficulty, LabExerciseKind Kind, string Source, string Prompt, IReadOnlyDictionary<string, double> Values, long Seed);

/// <summary>Fills a template with values and rejects anything undefined, degenerate or trivial.</summary>
public static class LabExerciseBuilder
{
    public static LabExercise? Build(LabExerciseTemplate template, IReadOnlyDictionary<string, double> values, long seed = 0)
    {
        ArgumentNullException.ThrowIfNull(template);
        ArgumentNullException.ThrowIfNull(values);
        var source = template.Pattern;
        foreach (var slot in template.Slots)
        {
            if (!values.TryGetValue(slot.Name, out var value)) return null;
            if (slot.NonZero && value == 0) return null;
            source = source.Replace('{' + slot.Name + '}', Format(value), StringComparison.Ordinal);
        }

        if (LabEngineBridge.Parse(source) is not { } node) return null;
        var free = LabEngineBridge.FreeVariables(node);
        if (template.Kind == LabExerciseKind.Solve && free.Count != 1) return null;
        if (template.Kind == LabExerciseKind.Evaluate && (free.Count != 0 || LabEngineBridge.Evaluate(node) is null)) return null;
        var prompt = template.Prompt.Replace("{expr}", ReadableMathFormatter.Format(node), StringComparison.Ordinal);
        foreach (var slot in template.Slots) prompt = prompt.Replace('{' + slot.Name + '}', values[slot.Name].ToString("R", CultureInfo.InvariantCulture), StringComparison.Ordinal);
        var id = template.Id + ":" + seed.ToString(CultureInfo.InvariantCulture) + ":" + string.Join("_", template.Slots.Select(slot => Format(values[slot.Name])));
        return new(id, template.Id, template.Topic, template.Difficulty, template.Kind, source, prompt, values, seed);
    }

    private static string Format(double value)
    {
        var text = value.ToString("R", CultureInfo.InvariantCulture);
        return value < 0 ? "(" + text + ")" : text;
    }
}

public sealed record LabSolutionStep(string Rule, string Math);

/// <summary>The recorded steps for an exercise, taken from the engine's own working. No model writes any of it.</summary>
public static class LabSolutionGenerator
{
    public static IReadOnlyList<LabSolutionStep> Generate(LabExercise exercise)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        var working = new LabEvaluator().Evaluate(exercise.Source).Working;
        if (working is null) return [];
        return working.Steps.Select(line => new LabSolutionStep(line.Caption, line.Math is { } math ? ReadableMathFormatter.Format(math) : string.Empty)).ToList();
    }
}

/// <summary>The engine's check of an exercise, kept so the lab can say how many were verified.</summary>
public sealed record LabAnswerCheck(bool Passed, string Method);

/// <summary>An exercise released to the person: the engine produced the answer and confirmed it.</summary>
/// <summary>AnswerSource is set when the answer is an expression in a variable rather than a number, so an entered answer is compared as a function.</summary>
public sealed record LabVerifiedExercise(LabExercise Exercise, IReadOnlyList<string> Answers, IReadOnlyList<double> AnswerValues, IReadOnlyList<LabSolutionStep> Steps, LabAnswerCheck Check, string? AnswerSource = null, double AnswerTolerance = 1e-9);

public static class LabAnswerVerifier
{
    private const double Tolerance = 1e-7;

    /// <summary>Computes the answer with the engine and checks it by putting it back into the problem. Null when it cannot be confirmed.</summary>
    public static LabVerifiedExercise? Verify(LabExercise exercise, LabAnswerShape shape = LabAnswerShape.Any)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        return exercise.Kind switch
        {
            LabExerciseKind.Evaluate => VerifyEvaluate(exercise, shape),
            LabExerciseKind.Compute => VerifyCompute(exercise, shape),
            _ => VerifySolve(exercise, shape)
        };
    }

    private static LabVerifiedExercise? VerifyEvaluate(LabExercise exercise, LabAnswerShape shape)
    {
        if (LabEngineBridge.Parse(exercise.Source) is not { } node || LabEngineBridge.Evaluate(node) is not { } value) return null;
        var result = new LabEvaluator().Evaluate(exercise.Source);
        var agrees = result.Forms.Any(form => form.Expression is { } expression && LabEngineBridge.Evaluate(expression) is { } other && Math.Abs(other - value) <= Tolerance * Math.Max(1, Math.Abs(value)));
        if (!agrees || !ShapeFits(value, shape)) return null;
        return new(exercise, [Number(value)], [value], LabSolutionGenerator.Generate(exercise), new(true, "evaluated by two engine routes"));
    }

    private static LabVerifiedExercise? VerifySolve(LabExercise exercise, LabAnswerShape shape)
    {
        if (LabEngineBridge.Parse(exercise.Source) is not BinaryExpression { Operator: "=" } given) return null;
        var working = new LabEvaluator().Evaluate(exercise.Source).Working;
        if (working is null || working.Answers.Count == 0) return null;
        var variable = LabEngineBridge.FreeVariables(given).SingleOrDefault();
        if (variable is null) return null;
        List<double> values = [];
        List<string> texts = [];
        foreach (var answer in working.Answers)
        {
            if (answer is not BinaryExpression { Operator: "=" } relation || relation.Left is not SymbolExpression symbol || symbol.Name != variable) return null;
            if (LabEngineBridge.Evaluate(relation.Right) is not { } value || !ShapeFits(value, shape)) return null;
            var map = new Dictionary<string, double> { [variable] = value };
            if (LabEngineBridge.Evaluate(given.Left, map) is not { } left || LabEngineBridge.Evaluate(given.Right, map) is not { } right) return null;
            if (Math.Abs(left - right) > Tolerance * Math.Max(1, Math.Max(Math.Abs(left), Math.Abs(right)))) return null;
            values.Add(value);
            texts.Add(ReadableMathFormatter.Format(answer));
        }

        return new(exercise, texts, values, LabSolutionGenerator.Generate(exercise), new(true, "each answer put back into the equation"));
    }

    private static readonly double[] SamplePoints = [0.7, 1.3, 2.1];

    /// <summary>
    /// A command the engine answers (a derivative, a limit, a determinant, a modulus). The answer is the engine's own result.
    /// Derivatives and limits are also checked against a numerical slope or the values around the point, so a wrong result is discarded.
    /// </summary>
    private static LabVerifiedExercise? VerifyCompute(LabExercise exercise, LabAnswerShape shape)
    {
        var parsed = LabEngineBridge.Parse(exercise.Source);
        if (parsed is BoundExpression { BinderKind: "integral", Lower: { } lower, Upper: { } upper } bound) return VerifyIntegral(exercise, bound, lower, upper, shape);
        if (parsed is not FunctionExpression command) return null;
        if (command.Name.ToLowerInvariant() is "newton" or "bisection" or "secant" or "trapezoid" or "simpson") return VerifyNumerical(exercise, command, shape);
        var result = new LabEvaluator().Evaluate(exercise.Source);
        ExpressionNode? answer = null;
        string? answerText = null;
        foreach (var form in result.Forms)
        {
            if (form.Expression is not { } expression) continue;
            answer = expression;
            answerText = form.Text;
            break;
        }

        if (answer is null || answerText is null) return null;
        var steps = LabSolutionGenerator.Generate(exercise);
        var free = LabEngineBridge.FreeVariables(answer);
        if (free.Count == 0)
        {
            if (LabEngineBridge.Evaluate(answer) is not { } value || !ShapeFits(value, shape)) return null;
            var name = command.Name.ToLowerInvariant();
            if (name is "limit" or "lim")
            {
                if (!LimitAgrees(command, value)) return null;
                return new(exercise, [Number(value)], [value], steps, new(true, "limit compared with values on both sides of the point"));
            }

            if (name == "odesolve")
            {
                if (!OdeAgrees(command, value)) return null;
                return new(exercise, [Number(value)], [value], steps, new(true, "differential equation compared with a second integration method"), null, DecimalTolerance(value));
            }

            return new(exercise, [Number(value)], [value], steps, new(true, "evaluated by the engine"));
        }

        if (!command.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) || !DerivativeAgrees(command, answer)) return null;
        if (LabEngineBridge.Parse(answerText) is not { } reparsed || LabEngineBridge.FreeVariables(reparsed).Count != free.Count) return null;
        return new(exercise, [ReadableMathFormatter.Format(answer)], [], steps, new(true, "derivative compared with a numerical slope at three points"), answerText);
    }

    /// <summary>A decimal answer asked to 3 places is accepted when it rounds to the same value. A whole or half answer must be exact.</summary>
    private static double DecimalTolerance(double value) => Math.Abs(value * 2 - Math.Round(value * 2)) < 1e-9 ? 1e-9 : 5e-4;

    private static bool OdeAgrees(FunctionExpression call, double value)
    {
        if (call.Arguments.Length != 6 || call.Arguments[1] is not SymbolExpression time || call.Arguments[2] is not SymbolExpression state) return false;
        if (LabEngineBridge.Evaluate(call.Arguments[3]) is not { } t0 || LabEngineBridge.Evaluate(call.Arguments[4]) is not { } y0 || LabEngineBridge.Evaluate(call.Arguments[5]) is not { } t1) return false;
        var rate = call.Arguments[0];
        var run = OdeSolver.Solve((t, y) => LabEngineBridge.Evaluate(rate, new Dictionary<string, double> { [time.Name] = t, [state.Name] = y[0] }) is { } slope ? [slope] : [double.NaN], t0, [y0], t1, OdeMethod.Rk4, new OdeOptions(NumericalTolerance.Tight, Step: (t1 - t0) / 2000));
        return run.Complete && Math.Abs(run.Final[0] - value) <= 1e-6 * Math.Max(1, Math.Abs(value));
    }

    /// <summary>A definite integral the engine answers, compared with Simpson's rule written out over many panels.</summary>
    private static LabVerifiedExercise? VerifyIntegral(LabExercise exercise, BoundExpression integral, ExpressionNode lowerLimit, ExpressionNode upperLimit, LabAnswerShape shape)
    {
        var result = new LabEvaluator().Evaluate(exercise.Source);
        var answer = result.Forms.Select(form => form.Expression).FirstOrDefault(expression => expression is not null);
        if (answer is null || LabEngineBridge.Evaluate(answer) is not { } value || !ShapeFits(value, shape)) return null;
        if (LabEngineBridge.Evaluate(lowerLimit) is not { } lower || LabEngineBridge.Evaluate(upperLimit) is not { } upper) return null;
        double F(double x) => LabEngineBridge.Evaluate(integral.Body, new Dictionary<string, double> { [integral.BinderName] = x }) ?? double.NaN;
        const int panels = 2000;
        var h = (upper - lower) / panels;
        var sum = F(lower) + F(upper);
        for (var i = 1; i < panels; i++) sum += (i % 2 == 1 ? 4 : 2) * F(lower + i * h);
        sum *= h / 3;
        if (!double.IsFinite(sum) || Math.Abs(sum - value) > 1e-7 * Math.Max(1, Math.Abs(value))) return null;
        return new(exercise, [Number(value)], [value], LabSolutionGenerator.Generate(exercise), new(true, "integral compared with Simpson's rule over 2000 panels"));
    }

    /// <summary>
    /// Root finders and quadrature rules run through the numerical methods themselves. A root is put back into the function,
    /// and a rule is compared with the same rule written out by hand, so a wrong value is discarded.
    /// </summary>
    private static LabVerifiedExercise? VerifyNumerical(LabExercise exercise, FunctionExpression call, LabAnswerShape shape)
    {
        var name = call.Name.ToLowerInvariant();
        var arguments = call.Arguments;
        if (arguments.Length < 2) return null;
        var names = LabEngineBridge.FreeVariables(arguments[0]);
        if (names.Count != 1) return null;
        var variable = names[0];
        double F(double x) => LabEngineBridge.Evaluate(arguments[0], new Dictionary<string, double> { [variable] = x }) ?? double.NaN;
        double? Argument(int index) => index < arguments.Length ? LabEngineBridge.Evaluate(arguments[index]) : null;
        var budget = new NumericalBudget(2000, 200_000);
        var tolerance = new NumericalTolerance(1e-12, 0);
        double value;
        string method;
        switch (name)
        {
            case "newton" when arguments.Length == 2 && Argument(1) is { } start:
            {
                var run = RootFinders.Newton(F, null, start, tolerance, budget);
                if (!run.Converged || Math.Abs(F(run.Value)) > 1e-8) return null;
                value = run.Value;
                method = "root put back into the function";
                break;
            }
            case "bisection" when arguments.Length == 3 && Argument(1) is { } lower && Argument(2) is { } upper:
            {
                var run = RootFinders.Bisection(F, lower, upper, tolerance, budget);
                if (!run.Converged || Math.Abs(F(run.Value)) > 1e-8) return null;
                value = run.Value;
                method = "root put back into the function";
                break;
            }
            case "secant" when arguments.Length == 3 && Argument(1) is { } first && Argument(2) is { } second:
            {
                var run = RootFinders.Secant(F, first, second, tolerance, budget);
                if (!run.Converged || Math.Abs(F(run.Value)) > 1e-8) return null;
                value = run.Value;
                method = "root put back into the function";
                break;
            }
            case "trapezoid" or "simpson" when arguments.Length == 4 && Argument(1) is { } a && Argument(2) is { } b && Argument(3) is { } count && count >= 2 && Math.Abs(count - Math.Round(count)) < 1e-9:
            {
                var n = (int)Math.Round(count);
                var run = name == "trapezoid" ? Quadrature.Trapezoid(F, a, b, n) : Quadrature.Simpson(F, a, b, n);
                if (!run.Converged) return null;
                var h = (b - a) / n;
                double written;
                if (name == "trapezoid")
                {
                    written = (F(a) + F(b)) / 2;
                    for (var i = 1; i < n; i++) written += F(a + i * h);
                    written *= h;
                }
                else
                {
                    if (n % 2 != 0) return null;
                    written = F(a) + F(b);
                    for (var i = 1; i < n; i++) written += (i % 2 == 1 ? 4 : 2) * F(a + i * h);
                    written *= h / 3;
                }

                if (!double.IsFinite(written) || Math.Abs(written - run.Value) > 1e-9 * Math.Max(1, Math.Abs(written))) return null;
                value = run.Value;
                method = "rule compared with the same rule written out term by term";
                break;
            }
            default:
                return null;
        }

        if (!double.IsFinite(value) || !ShapeFits(value, shape)) return null;
        return new(exercise, [Number(value)], [value], [], new(true, method), null, DecimalTolerance(value));
    }

    private static bool DerivativeAgrees(FunctionExpression call, ExpressionNode answer)
    {
        if (call.Arguments.Length != 2 || call.Arguments[1] is not SymbolExpression variable) return false;
        var function = call.Arguments[0];
        var names = LabEngineBridge.FreeVariables(function).Concat(LabEngineBridge.FreeVariables(answer)).Distinct(StringComparer.Ordinal).ToList();
        const double step = 1e-5;
        for (var index = 0; index < SamplePoints.Length; index++)
        {
            Dictionary<string, double> at = [];
            for (var position = 0; position < names.Count; position++) at[names[position]] = SamplePoints[(index + position) % SamplePoints.Length] + position * 0.25;
            var x = at[variable.Name];
            var up = new Dictionary<string, double>(at) { [variable.Name] = x + step };
            var down = new Dictionary<string, double>(at) { [variable.Name] = x - step };
            if (LabEngineBridge.Evaluate(function, up) is not { } high || LabEngineBridge.Evaluate(function, down) is not { } low || LabEngineBridge.Evaluate(answer, at) is not { } claimed) return false;
            var slope = (high - low) / (2 * step);
            if (Math.Abs(slope - claimed) > 1e-4 * Math.Max(1, Math.Abs(claimed))) return false;
        }

        return true;
    }

    private static bool LimitAgrees(FunctionExpression call, double value)
    {
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression variable || LabEngineBridge.Evaluate(call.Arguments[2]) is not { } point) return false;
        foreach (var offset in new[] { 1e-5, -1e-5 })
        {
            var map = new Dictionary<string, double> { [variable.Name] = point + offset };
            if (LabEngineBridge.Evaluate(call.Arguments[0], map) is not { } near || Math.Abs(near - value) > 1e-3 * Math.Max(1, Math.Abs(value))) return false;
        }

        return true;
    }

    private static bool ShapeFits(double value, LabAnswerShape shape) => shape == LabAnswerShape.Any || Math.Abs(value - Math.Round(value)) < 1e-9;

    private static string Number(double value) => Math.Abs(value - Math.Round(value)) < 1e-9 ? Math.Round(value).ToString(CultureInfo.InvariantCulture) : value.ToString("R", CultureInfo.InvariantCulture);
}

public sealed record LabGeneratedSet(IReadOnlyList<LabVerifiedExercise> Exercises, int Verified, int Discarded, long Seed);

/// <summary>Builds exercises until the requested number have been verified. A failing exercise is discarded, never shown with a warning.</summary>
public static class LabExerciseGenerator
{
    public static LabGeneratedSet Generate(LabExerciseTemplate template, int count, long seed)
    {
        ArgumentNullException.ThrowIfNull(template);
        var randomizer = new LabParameterRandomizer(seed);
        List<LabVerifiedExercise> accepted = [];
        var discarded = 0;
        var limit = Math.Max(count, 1) * 40;
        for (var attempt = 0; attempt < limit && accepted.Count < count; attempt++)
        {
            var values = randomizer.Next(template);
            var exercise = LabExerciseBuilder.Build(template, values, seed);
            var verified = exercise is null ? null : LabAnswerVerifier.Verify(exercise, template.AnswerShape);
            if (verified is null || accepted.Any(item => item.Exercise.Id == verified.Exercise.Id)) { discarded++; continue; }
            accepted.Add(verified);
        }

        return new(accepted, accepted.Count, discarded, seed);
    }
}

/// <summary>Reveals a solution one step at a time. The answer stays hidden until the last step is reached or the person asks for it.</summary>
public sealed class LabStepLadder
{
    private readonly LabVerifiedExercise _exercise;
    private bool _answerShown;

    public LabStepLadder(LabVerifiedExercise exercise, int revealed = 0)
    {
        _exercise = exercise ?? throw new ArgumentNullException(nameof(exercise));
        Revealed = Math.Clamp(revealed, 0, exercise.Steps.Count);
    }

    public int Revealed { get; private set; }
    public int Total => _exercise.Steps.Count;
    public IReadOnlyList<LabSolutionStep> Visible => _exercise.Steps.Take(Revealed).ToList();
    public bool AnswerVisible => _answerShown || (Total > 0 && Revealed >= Total);
    public IReadOnlyList<string> Answers => AnswerVisible ? _exercise.Answers : [];

    public bool RevealNext()
    {
        if (Revealed >= Total) return false;
        Revealed++;
        return true;
    }

    public void ShowAnswer() => _answerShown = true;
}

public sealed record LabLadderPosition(string ExerciseId, int Revealed);

/// <summary>Remembers how far each exercise was revealed so the person can return to the same point.</summary>
public sealed class LabLadderMemory
{
    private readonly LabRecordStore<LabLadderPosition> _store;

    public LabLadderMemory(string? path) => _store = new(path);

    public int Position(string exerciseId) => _store.Items.LastOrDefault(item => item.ExerciseId == exerciseId)?.Revealed ?? 0;

    public void Save(string exerciseId, int revealed)
    {
        _store.Remove(item => item.ExerciseId == exerciseId);
        _store.Add(new(exerciseId, Math.Max(0, revealed)));
    }
}

public sealed record LabLastPractice(string TemplateId, long Seed);

/// <summary>Remembers which template and set number the person was on, so the same exercise comes back with its ladder position.</summary>
public sealed class LabPracticeResume
{
    private readonly LabRecordStore<LabLastPractice> _store;

    public LabPracticeResume(string? path) => _store = new(path);

    public LabLastPractice? Last => _store.Items.Count == 0 ? null : _store.Items[^1];

    public void Save(string templateId, long seed)
    {
        _store.Clear();
        _store.Add(new(templateId, seed));
    }

    public void Forget() => _store.Clear();
}

public enum LabHintKind { Rule, FirstOperation, NextStep }

public sealed record LabHint(int Tier, LabHintKind Kind, string Text);

/// <summary>Hints of rising detail taken from the verified steps. None of them is the final answer; the answer waits for a request.</summary>
public sealed class LabHintTiers
{
    private readonly List<LabHint> _hints = [];
    private int _given;

    public LabHintTiers(LabVerifiedExercise exercise)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        var usable = exercise.Steps.Where(step => !string.IsNullOrWhiteSpace(step.Rule) || !string.IsNullOrWhiteSpace(step.Math)).ToList();
        var answerTexts = exercise.Answers.Select(answer => answer.Replace(" ", string.Empty, StringComparison.Ordinal)).ToList();
        bool IsAnswer(string text) => answerTexts.Contains(text.Replace(" ", string.Empty, StringComparison.Ordinal));
        if (usable.Count > 0 && !string.IsNullOrWhiteSpace(usable[0].Rule)) _hints.Add(new(1, LabHintKind.Rule, usable[0].Rule));
        var operation = usable.Skip(1).FirstOrDefault(step => !string.IsNullOrWhiteSpace(step.Math) && !IsAnswer(step.Math));
        if (operation is not null) _hints.Add(new(2, LabHintKind.FirstOperation, operation.Math));
        var later = usable.Skip(2).Where(step => !string.IsNullOrWhiteSpace(step.Math) && !IsAnswer(step.Math)).Skip(1).FirstOrDefault();
        if (later is not null) _hints.Add(new(3, LabHintKind.NextStep, later.Math));
    }

    public int Available => _hints.Count;
    public int Used => _given;
    public IReadOnlyList<LabHint> Given => _hints.Take(_given).ToList();

    public LabHint? Next()
    {
        if (_given >= _hints.Count) return null;
        return _hints[_given++];
    }
}

public enum LabDifficultyReason { Held, MovedUpAfterSuccess, MovedDownAfterMisses, SetByPerson, NotEnoughAttempts }

public sealed record LabDifficultyChange(int Level, LabDifficultyReason Reason);

/// <summary>Moves difficulty by one level at a time from recent results, and always yields to a level the person sets.</summary>
public static class LabDifficultyTuner
{
    public static LabDifficultyChange Adjust(int current, IReadOnlyList<bool> recentResults)
    {
        ArgumentNullException.ThrowIfNull(recentResults);
        current = Math.Clamp(current, 1, 5);
        var window = recentResults.TakeLast(5).ToList();
        if (window.Count < 3) return new(current, LabDifficultyReason.NotEnoughAttempts);
        var rate = window.Count(result => result) / (double)window.Count;
        if (rate >= 0.8 && current < 5) return new(current + 1, LabDifficultyReason.MovedUpAfterSuccess);
        if (rate <= 0.4 && current > 1) return new(current - 1, LabDifficultyReason.MovedDownAfterMisses);
        return new(current, LabDifficultyReason.Held);
    }

    public static LabDifficultyChange Manual(int level) => new(Math.Clamp(level, 1, 5), LabDifficultyReason.SetByPerson);
}

/// <summary>Writes a set of released exercises as plain text. Nothing is regenerated, and answers appear only when asked for.</summary>
public static class LabExerciseExport
{
    public static string Set(IReadOnlyList<LabVerifiedExercise> exercises, string title, bool includeAnswers)
    {
        ArgumentNullException.ThrowIfNull(exercises);
        var text = new StringBuilder();
        text.AppendLine(title.Trim());
        text.AppendLine();
        for (var index = 0; index < exercises.Count; index++)
        {
            text.AppendLine($"{index + 1}. {exercises[index].Exercise.Prompt}");
            if (includeAnswers && exercises[index].Check.Passed) text.AppendLine("   Answer: " + string.Join("; ", exercises[index].Answers));
        }

        return text.ToString();
    }

    /// <summary>The key, in the same order as the set, copied from the recorded checks.</summary>
    public static string Key(IReadOnlyList<LabVerifiedExercise> exercises, string title)
    {
        ArgumentNullException.ThrowIfNull(exercises);
        var text = new StringBuilder();
        text.AppendLine(title.Trim());
        text.AppendLine();
        for (var index = 0; index < exercises.Count; index++)
        {
            var item = exercises[index];
            text.AppendLine($"{index + 1}. {string.Join("; ", item.Answers)} ({(item.Check.Passed ? "verified: " + item.Check.Method : "not verified")})");
        }

        return text.ToString();
    }
}

public enum LabAttemptOutcome { Correct, Incorrect, Unreadable }

public sealed record LabAttempt(string Id, DateTimeOffset At, string ExerciseId, string Topic, int Difficulty, string Answer, LabAttemptOutcome Outcome, int HintsUsed, int StepsRevealed);

/// <summary>
/// Records the answers a person enters and whether they match the engine's verified answer. Equivalent forms count as
/// correct. It also supplies the learning timeline with the attempts it kept.
/// </summary>
public sealed class LabAttemptTracker : ILabLearningRecordSource
{
    private readonly LabRecordStore<LabAttempt> _store;
    private readonly Func<DateTimeOffset> _clock;

    public LabAttemptTracker(string? path, Func<DateTimeOffset>? clock = null)
    {
        _store = new(path);
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
    }

    public IReadOnlyList<LabAttempt> Attempts => _store.Items;

    public LabAttempt Record(LabVerifiedExercise exercise, string? answer, int hintsUsed = 0, int stepsRevealed = 0)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        var outcome = Compare(exercise, answer);
        var attempt = new LabAttempt(Guid.NewGuid().ToString("N"), _clock(), exercise.Exercise.Id, exercise.Exercise.Topic, exercise.Exercise.Difficulty, (answer ?? string.Empty).Trim(), outcome, hintsUsed, stepsRevealed);
        _store.Add(attempt);
        return attempt;
    }

    /// <summary>Checks an answer against the verified one. A solved variable may be written bare ("3") or as a relation ("x = 3").</summary>
    public static LabAttemptOutcome Compare(LabVerifiedExercise exercise, string? answer)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        if (string.IsNullOrWhiteSpace(answer)) return LabAttemptOutcome.Unreadable;
        if (exercise.AnswerSource is { } source) return CompareFunction(source, answer);
        var parts = answer.Split([';', ','],StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).Where(part => part.Length > 0).ToList();
        if (exercise.Exercise.Kind == LabExerciseKind.Evaluate) parts = [answer.Trim()];
        List<double> given = [];
        foreach (var part in parts)
        {
            var text = part;
            var equals = text.IndexOf('=');
            if (equals >= 0) text = text[(equals + 1)..];
            if (LabEngineBridge.Parse(text) is not { } node || LabEngineBridge.Evaluate(node) is not { } value) return LabAttemptOutcome.Unreadable;
            given.Add(value);
        }

        if (given.Count == 0) return LabAttemptOutcome.Unreadable;
        var expected = exercise.AnswerValues;
        bool Matches(double a, double b) => Math.Abs(a - b) <= exercise.AnswerTolerance * (exercise.AnswerTolerance > 1e-6 ? 1 : Math.Max(1, Math.Abs(b)));
        var sameSet = expected.All(value => given.Any(entered => Matches(entered, value))) && given.All(entered => expected.Any(value => Matches(entered, value)));
        return sameSet ? LabAttemptOutcome.Correct : LabAttemptOutcome.Incorrect;
    }

    /// <summary>An answer that is an expression is right when it takes the same values as the engine's answer at several points.</summary>
    private static LabAttemptOutcome CompareFunction(string expectedSource, string answer)
    {
        var text = answer;
        var equals = text.IndexOf('=');
        if (equals >= 0) text = text[(equals + 1)..];
        if (LabEngineBridge.Parse(expectedSource) is not { } expected) return LabAttemptOutcome.Incorrect;
        if (LabEngineBridge.Parse(text) is not { } entered) return LabAttemptOutcome.Unreadable;
        var names = LabEngineBridge.FreeVariables(expected);
        if (LabEngineBridge.FreeVariables(entered).Any(name => !names.Contains(name, StringComparer.Ordinal))) return LabAttemptOutcome.Incorrect;
        double[] points = [0.7, 1.3, 2.1, 3.4];
        for (var index = 0; index < points.Length; index++)
        {
            Dictionary<string, double> at = [];
            for (var position = 0; position < names.Count; position++) at[names[position]] = points[(index + position) % points.Length] + position * 0.25;
            if (LabEngineBridge.Evaluate(expected, at) is not { } want) return LabAttemptOutcome.Incorrect;
            if (LabEngineBridge.Evaluate(entered, at) is not { } got || Math.Abs(got - want) > 1e-7 * Math.Max(1, Math.Abs(want))) return LabAttemptOutcome.Incorrect;
        }

        return LabAttemptOutcome.Correct;
    }

    public int CorrectCount(string? topic = null) => Filter(topic).Count(attempt => attempt.Outcome == LabAttemptOutcome.Correct);

    public double? Accuracy(string? topic = null)
    {
        var list = Filter(topic).ToList();
        return list.Count == 0 ? null : list.Count(attempt => attempt.Outcome == LabAttemptOutcome.Correct) / (double)list.Count;
    }

    public IReadOnlyList<bool> RecentResults(string? topic = null, int count = 5) => Filter(topic).TakeLast(count).Select(attempt => attempt.Outcome == LabAttemptOutcome.Correct).ToList();

    private IEnumerable<LabAttempt> Filter(string? topic) => string.IsNullOrWhiteSpace(topic) ? _store.Items : _store.Items.Where(attempt => string.Equals(attempt.Topic, topic, StringComparison.OrdinalIgnoreCase));

    public IReadOnlyList<LabLearningRecord> Records()
        => _store.Items.Select(attempt => new LabLearningRecord(attempt.Id, attempt.At, attempt.Topic, LabLearningKind.ExerciseAttempted, attempt.Outcome == LabAttemptOutcome.Correct ? "correct" : attempt.Outcome == LabAttemptOutcome.Incorrect ? "not correct" : "not readable")).ToList();
}
