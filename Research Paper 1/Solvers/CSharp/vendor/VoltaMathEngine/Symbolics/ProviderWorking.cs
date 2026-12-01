using VoltaMathEngine.Expressions;
using VoltaMathEngine.Formulas;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// The worked display for any group provider's answer: what was asked as MathPrint, the rules the provider recorded while it decided the
/// result, the result as an equation, and the conditions it holds under. Nothing is written here that the provider did not report, so an
/// operation that records no rules shows only the question and the answer. A refusal shows the provider's own reason.
/// </summary>
public static class ProviderWorking
{
    /// <param name="given">What was asked, in the form the person should see it.</param>
    /// <param name="target">When the answer is a value of one unknown (y = ...), that unknown; otherwise the answer is shown as given = result.</param>
    /// <param name="call">The call that was answered, whose pieces the explanation puts into the method; defaults to <paramref name="given"/>.</param>
    /// <param name="context">Extra lines about the question, such as the initial conditions of a differential equation.</param>
    public static SolveDisplay? Build(ExpressionNode given, SymbolicResult result, ExpressionNode? target = null, IReadOnlyList<string>? context = null, ExpressionNode? call = null)
    {
        ArgumentNullException.ThrowIfNull(given);
        ArgumentNullException.ThrowIfNull(result);
        if (!ProviderCalls.IsProviderOperation(result.Operation)) return null;
        var heading = Heading(result.Operation!);
        var notes = new List<string>(context ?? []);
        if (!result.IsSuccess || result.Expression is null)
        {
            notes.Add(result.Diagnostic ?? "The provider gave no result.");
            notes.AddRange(result.Notes ?? []);
            return new SolveDisplay(heading, ProviderNotation.Present(given), [], [], notes, []);
        }
        target ??= SolvedFunction(call ?? given, result);
        IReadOnlyList<ExpressionNode> answers = [new BinaryExpression("=", target ?? given, result.Expression)];
        if (ProviderAnswerForm.For(call ?? given, result) is { } form) { answers = form.Answers; notes.AddRange(form.Notes); }
        notes.AddRange(result.Notes ?? []);
        var steps = ProviderExplanations.Working(result.Operation!, call ?? given, result.Expression).ToList();
        steps.AddRange(result.AppliedRules.Select(rule => new SolveDisplayLine(RuleCaption(rule), ProviderRuleMath.For(result.Operation!, rule, call ?? given, result.Expression) is { } math ? ProviderNotation.Present(math) : null)));
        notes.AddRange(result.ValidityConditions.Select(static condition => "Valid where " + ReadableMathFormatter.Format(condition) + ".").Distinct());
        if (steps.Count == 0) notes.Add("This operation does not record intermediate steps.");
        return new SolveDisplay(heading, given, steps, answers, notes, []);
    }

    /// <summary>
    /// A typed ode call that returns the solution as an explicit function is shown as y = solution and not as the call it came from, the way a primed equation already is.
    /// An implicit relation, a vector of conditions, or a result that is not a function of the unknown keeps the call on the left.
    /// </summary>
    private static ExpressionNode? SolvedFunction(ExpressionNode call, SymbolicResult result)
    {
        if (call is not FunctionExpression function || result.Expression is null or FunctionExpression { Name: "vector" } or BinaryExpression { Operator: "=" }) return null;
        var unknown = result.Operation switch
        {
            "ode-separable-solve" when function.Arguments.Length > 3 => function.Arguments[3],
            "ode-homogeneous" when function.Arguments.Length > 2 => function.Arguments[2],
            "ode-linear" or "ode-bernoulli" or "ode-constant-coefficient" or "ode-undetermined-coefficients" or "ode-euler-cauchy" or "ode-nth-order-constant-coefficient" or "ode-two-point-boundary" => new SymbolExpression("y"),
            "ode-logistic" => new SymbolExpression("P"),
            _ => null
        };
        return unknown as SymbolExpression;
    }

    /// <summary>
    /// The decimal value of an exact answer that has an irrational part (a surd, pi, a logarithm), as one line: "Decimal approximation: 6.7082, 2.23607"
    /// for a vector and rows joined by semicolons for a matrix. Null when every entry is rational (the exact form already is the number), when an entry
    /// still has an unknown in it, or when an entry has no finite real value.
    /// </summary>
    public static string? ApproximationNote(ExpressionNode result)
    {
        ArgumentNullException.ThrowIfNull(result);
        IReadOnlyList<IReadOnlyList<ExpressionNode>> rows = result switch
        {
            MatrixExpression m => [.. Enumerable.Range(0, m.Rows).Select(i => (IReadOnlyList<ExpressionNode>)[.. Enumerable.Range(0, m.Columns).Select(j => m[i, j])])],
            FunctionExpression { Name: "vector" } v => [v.Arguments],
            _ => [[result]]
        };
        var anyIrrational = false;
        var text = new List<string>();
        foreach (var row in rows)
        {
            var cells = new List<string>();
            foreach (var entry in row)
            {
                if (entry.TraversePreOrder().OfType<SymbolExpression>().Any(static s => s.Name is not ("pi" or "e"))) return null;
                if (!Calculus.DoubleFunction.TryCompile(entry, "", out var f, out _) || !double.IsFinite(f(0))) return null;
                if (!Calculus.Ex.TryRational(entry, out _)) anyIrrational = true;
                cells.Add(f(0).ToString("G10", System.Globalization.CultureInfo.InvariantCulture));
            }
            text.Add(string.Join(", ", cells));
        }
        if (!anyIrrational) return null;
        return "Decimal approximation: " + (rows.Count > 1 ? "[" + string.Join("; ", text) + "]" : string.Join(", ", text));
    }

    private static readonly HashSet<string> Acronyms = new(StringComparer.Ordinal) { "ode", "dft", "fft" };

    private static string Heading(string operation) => Capitalize(string.Join(' ', operation.Split('-').Select(static word => Acronyms.Contains(word) ? word.ToUpperInvariant() : word)));

    private static string RuleCaption(string rule)
    {
        var at = rule.IndexOf("-checked-", StringComparison.Ordinal);
        var rest = at < 0 ? "" : rule[(at + "-checked-".Length)..];
        var how = rest.StartsWith("exactly-", StringComparison.Ordinal) ? "exactly" : rest.StartsWith("numerically-", StringComparison.Ordinal) ? "numerically" : null;
        if (how is null) return Capitalize(rule.Replace('-', ' ').Replace('_', ' ')) + ".";
        return Capitalize(rule[..at].Replace('-', ' ').Replace('_', ' ')) + ", checked " + how + ": " + rest[(how.Length + 1)..].Replace('-', ' ').Replace('_', ' ') + ".";
    }

    private static string Capitalize(string words) => words.Length == 0 ? words : char.ToUpperInvariant(words[0]) + words[1..];
}
