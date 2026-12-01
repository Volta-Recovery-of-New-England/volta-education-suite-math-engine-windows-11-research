using System.Text.RegularExpressions;
using VoltaMathEngine.Ai;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

public enum LabTranslationOrigin { Grammar, Model }

public enum LabExampleStatus { NotChecked, Passed, Failed }

/// <summary>
/// Words turned into an expression. A proposal is only ever a proposal: it parsed, but nothing says it means what the
/// words meant until the person accepts it, and it never claims more than the examples it passed.
/// </summary>
public sealed record LabTranslationProposal(string Phrase, string Expression, LabTranslationOrigin Origin, LabExampleStatus Examples = LabExampleStatus.NotChecked)
{
    public bool IsVerified => false;
}

public enum LabTranslationOutcomeKind { Translated, NeedsClarification, NotTranslatable }

public sealed record LabTranslationReading(string Meaning, string Expression);

public sealed record LabTranslationOutcome(LabTranslationOutcomeKind Kind, LabTranslationProposal? Proposal, IReadOnlyList<LabTranslationReading> Readings)
{
    public static LabTranslationOutcome Of(LabTranslationProposal proposal) => new(LabTranslationOutcomeKind.Translated, proposal, []);
    public static LabTranslationOutcome None { get; } = new(LabTranslationOutcomeKind.NotTranslatable, null, []);
}

/// <summary>A fixed phrase grammar. It covers the common wordings and refuses everything else, so it never guesses.</summary>
public static class LabPhraseGrammar
{
    private const string Operand = @"(?:-?\d+(?:\.\d+)?|(?<![a-z])[a-z]\b|\([^()]*\))";

    private static readonly (Regex Pattern, string Template)[] Rules =
    [
        (R($@"for every ([a-z]),? ([a-z]) (?:increases|grows|goes up|rises) by ({Operand})"), "($2=$3*$1)"),
        (R($@"for every ([a-z]),? ([a-z]) (?:decreases|shrinks|goes down|falls|drops) by ({Operand})"), "($2=-$3*$1)"),
        (R($@"for every (?:-?\d+(?:\.\d+)?),? ({Operand}) (?:increases|grows|goes up|rises) by ({Operand})"), "($1+$2)"),
        (R($@"for every (?:-?\d+(?:\.\d+)?),? ({Operand}) (?:decreases|shrinks|goes down|falls|drops) by ({Operand})"), "($1-$2)"),
        (R($@"({Operand}) (?:increases|grows|goes up|rises) by ({Operand})"), "($1+$2)"),
        (R($@"({Operand}) (?:decreases|shrinks|goes down|falls|drops) by ({Operand})"), "($1-$2)"),
        (R($@"(?:negative|^minus) ({Operand})"), "(-$1)"),
        (R($@"({Operand}) (?:percent|%) of ({Operand})"), "($1/100*$2)"),
        (R($@"({Operand}) more than ({Operand})"), "($2+$1)"),
        (R($@"({Operand}) less than ({Operand})"), "($2-$1)"),
        (R($@"(?:the )?square of ({Operand})"), "($1^2)"),
        (R($@"(?:the )?sum of ({Operand}) and ({Operand})"), "($1+$2)"),
        (R($@"(?:the )?difference of ({Operand}) and ({Operand})"), "($1-$2)"),
        (R($@"(?:the )?product of ({Operand}) and ({Operand})"), "($1*$2)"),
        (R($@"(?:the )?quotient of ({Operand}) and ({Operand})"), "($1/$2)"),
        (R($@"({Operand}) raised to the power of ({Operand})"), "($1^$2)"),
        (R($@"({Operand}) to the power of ({Operand})"), "($1^$2)"),
        (R($@"square root of ({Operand})"), "sqrt($1)"),
        (R($@"({Operand}) squared"), "($1^2)"),
        (R($@"({Operand}) cubed"), "($1^3)"),
        (R($@"(?:twice|double) ({Operand})"), "(2*$1)"),
        (R($@"triple ({Operand})"), "(3*$1)"),
        (R($@"half of ({Operand})"), "($1/2)"),
        (R($@"({Operand}) (?:times|multiplied by) ({Operand})"), "($1*$2)"),
        (R($@"({Operand}) divided by ({Operand})"), "($1/$2)"),
        (R($@"({Operand}) (?:plus|added to) ({Operand})"), "($1+$2)"),
        (R($@"({Operand}) (?:minus|less) ({Operand})"), "($1-$2)")
    ];

    private static readonly (Regex Pattern, string Operator)[] Relations =
    [
        (R(@"\s+is at least\s+"), ">="),
        (R(@"\s+is at most\s+"), "<="),
        (R(@"\s+is greater than\s+"), ">"),
        (R(@"\s+is less than\s+"), "<"),
        (R(@"\s+(?:is equal to|equals|is)\s+"), "=")
    ];

    private static readonly Regex LeadIn = R(@"^(?:what(?:'s| is| are)|how much is|calculate|compute|evaluate|find|simplify|solve|work out|tell me)\s+(?:the (?:value|result) of\s+)?");

    private static readonly Regex NumberRun = R(@"\b(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety|hundred)(?:[\s-]+(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety|hundred))*\b");

    private static readonly Dictionary<string, int> NumberWords = new(StringComparer.Ordinal)
    {
        ["zero"] = 0, ["one"] = 1, ["two"] = 2, ["three"] = 3, ["four"] = 4, ["five"] = 5, ["six"] = 6, ["seven"] = 7, ["eight"] = 8, ["nine"] = 9,
        ["ten"] = 10, ["eleven"] = 11, ["twelve"] = 12, ["thirteen"] = 13, ["fourteen"] = 14, ["fifteen"] = 15, ["sixteen"] = 16, ["seventeen"] = 17,
        ["eighteen"] = 18, ["nineteen"] = 19, ["twenty"] = 20, ["thirty"] = 30, ["forty"] = 40, ["fifty"] = 50, ["sixty"] = 60, ["seventy"] = 70,
        ["eighty"] = 80, ["ninety"] = 90
    };

    /// <summary>Spoken numbers become digits: "twenty three" is 23, "two hundred five" is 205.</summary>
    private static string DigitsForWords(string text) => NumberRun.Replace(text, match =>
    {
        var total = 0;
        var current = 0;
        foreach (var word in match.Value.Split([' ', '-', '\t'], StringSplitOptions.RemoveEmptyEntries))
        {
            if (word == "hundred") current = Math.Max(1, current) * 100;
            else { total += current; current = NumberWords[word]; }
        }

        return (total + current).ToString(System.Globalization.CultureInfo.InvariantCulture);
    });

    private static readonly Regex Given = R(@"^(.*?)\s*,?\s+(?:if|when|for|given(?: that)?|where|and)\s+([a-z])\s*(?:is|=|equals)\s*(-?\d+(?:\.\d+)?)$");

    /// <summary>A trailing "if x is 4" puts that number in for the letter, so "y=3x+2 if x is 4" becomes "y=3*4+2".</summary>
    private static string ApplyGiven(string text)
    {
        for (var pass = 0; pass < 6; pass++)
        {
            var match = Given.Match(text);
            if (!match.Success) break;
            var letter = match.Groups[2].Value;
            var value = match.Groups[3].Value;
            var body = Regex.Replace(match.Groups[1].Value, $@"(?<=[\d)])\s*(?<![a-z]){letter}(?![a-z])", "*" + value, RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250));
            text = Regex.Replace(body, $@"(?<![a-z]){letter}(?![a-z])", value, RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250));
        }

        return text;
    }

    private static Regex R(string pattern) => new(pattern, RegexOptions.IgnoreCase | RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250));

    /// <summary>The expression text for a phrase, or null when the grammar does not cover it.</summary>
    public static string? Translate(string? phrase)
    {
        if (string.IsNullOrWhiteSpace(phrase)) return null;
        var text = ApplyGiven(DigitsForWords(LeadIn.Replace(phrase.Trim().TrimEnd('.', '?', '!').ToLowerInvariant(), string.Empty)));
        string? result = null;
        foreach (var (pattern, op) in Relations)
        {
            var match = pattern.Match(text);
            if (!match.Success) continue;
            var left = Rewrite(text[..match.Index]);
            var right = Rewrite(text[(match.Index + match.Length)..]);
            if (left is null || right is null) return null;
            result = Unwrap(left) + op + Unwrap(right);
            break;
        }

        result ??= Rewrite(text);
        if (result is null) return null;
        var final = Unwrap(result);
        return LabEngineBridge.Parse(final) is not null ? final : null;
    }

    private static string? Rewrite(string text)
    {
        var current = text.Trim();
        for (var pass = 0; pass < 8; pass++)
        {
            var changed = false;
            foreach (var (pattern, template) in Rules)
            {
                var next = pattern.Replace(current, template);
                if (next == current) continue;
                current = next;
                changed = true;
            }

            if (!changed) break;
        }

        // Any run of two letters left over is a word the grammar does not know.
        return Regex.IsMatch(current.Replace("sqrt", string.Empty, StringComparison.Ordinal), "[a-z]{2,}", RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250)) ? null : current;
    }

    private static string Unwrap(string text) => text.Length > 2 && text[0] == '(' && text[^1] == ')' && Balanced(text[1..^1]) ? text[1..^1] : text;

    private static bool Balanced(string text)
    {
        var depth = 0;
        foreach (var character in text)
        {
            if (character == '(') depth++;
            else if (character == ')' && --depth < 0) return false;
        }

        return depth == 0;
    }

    /// <summary>The readings of a phrase whose grouping the words leave open, such as "twice x plus 3".</summary>
    public static IReadOnlyList<LabTranslationReading> Readings(string? phrase)
    {
        if (string.IsNullOrWhiteSpace(phrase)) return [];
        var text = ApplyGiven(DigitsForWords(LeadIn.Replace(phrase.Trim().TrimEnd('.', '?', '!').ToLowerInvariant(), string.Empty)));
        var match = Regex.Match(text, $@"^(twice|double|triple|half of) ({Operand}) (plus|minus) ({Operand})$", RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250));
        if (!match.Success) return [];
        var factor = match.Groups[1].Value switch { "twice" or "double" => "2*", "triple" => "3*", _ => "1/2*" };
        var a = match.Groups[2].Value;
        var op = match.Groups[3].Value == "plus" ? "+" : "-";
        var b = match.Groups[4].Value;
        return
        [
            new($"{match.Groups[1].Value} {a}, then {match.Groups[3].Value} {b}", $"{factor}{a}{op}{b}"),
            new($"{match.Groups[1].Value} the whole of {a} {match.Groups[3].Value} {b}", $"{factor}({a}{op}{b})")
        ];
    }
}

/// <summary>Turns words into a proposed expression: the grammar first, then the local model, and every candidate must parse.</summary>
public sealed class LabTranslator
{
    private readonly LocalRuntime _runtime;

    public LabTranslator(LocalRuntime runtime) => _runtime = runtime ?? throw new ArgumentNullException(nameof(runtime));

    /// <summary>What the built-in grammar alone makes of a phrase, or null when it has no reading and a model would be needed.</summary>
    public static LabTranslationOutcome? TranslateWithGrammar(string? phrase)
    {
        if (string.IsNullOrWhiteSpace(phrase)) return LabTranslationOutcome.None;
        var readings = LabPhraseGrammar.Readings(phrase);
        if (readings.Count > 1)
        {
            var open = LabAmbiguityClarifier.Decide(readings);
            return open.Count > 1
                ? new(LabTranslationOutcomeKind.NeedsClarification, null, open)
                : LabTranslationOutcome.Of(new(phrase.Trim(), open[0].Expression, LabTranslationOrigin.Grammar));
        }

        return LabPhraseGrammar.Translate(phrase) is { } known ? LabTranslationOutcome.Of(new(phrase.Trim(), known, LabTranslationOrigin.Grammar)) : null;
    }

    public async Task<LabTranslationOutcome> TranslateAsync(string? phrase, LabAiConnection connection, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        if (string.IsNullOrWhiteSpace(phrase)) return LabTranslationOutcome.None;
        if (TranslateWithGrammar(phrase) is { } offline) return offline;
        var reply = await LabModelCall.AskAsync(_runtime, connection,
            "Write the single math expression or equation for the words below. Reply with only the expression in plain keyboard notation, using x, y or other letters for unknowns. Do not solve it and do not add any words.",
            phrase.Trim(), 64, timeout, cancellationToken).ConfigureAwait(false);
        var candidate = reply?.Split('\n')[0].Trim().Trim('`', '.', ' ');
        return !string.IsNullOrWhiteSpace(candidate) && LabEngineBridge.Parse(candidate) is not null
            ? LabTranslationOutcome.Of(new(phrase.Trim(), candidate, LabTranslationOrigin.Model))
            : LabTranslationOutcome.None;
    }
}

/// <summary>Asks the person to choose only when the readings really differ; if the engine finds them equal there is nothing to ask.</summary>
public static class LabAmbiguityClarifier
{
    public static IReadOnlyList<LabTranslationReading> Decide(IReadOnlyList<LabTranslationReading> readings)
    {
        ArgumentNullException.ThrowIfNull(readings);
        if (readings.Count < 2) return readings;
        for (var index = 1; index < readings.Count; index++)
        {
            var report = LabEquivalenceChecker.Check(readings[0].Expression, readings[index].Expression);
            if (report is null || !report.IsVerified) return readings;
        }

        return [readings[0]];
    }
}

/// <summary>Reads an expression back as plain English from its parsed structure alone.</summary>
public static class LabPlainEnglish
{
    public static string? Describe(string? expression) => LabEngineBridge.Parse(expression) is { } node ? Say(node) : null;

    public static string Say(ExpressionNode node) => node switch
    {
        BinaryExpression binary => binary.Operator switch
        {
            "+" => $"{Say(binary.Left)} plus {Say(binary.Right)}",
            "-" => $"{Say(binary.Left)} minus {Say(binary.Right)}",
            "*" => $"{Say(binary.Left)} times {Say(binary.Right)}",
            "/" => $"{Say(binary.Left)} divided by {Say(binary.Right)}",
            "^" => $"{Say(binary.Left)} to the power of {Say(binary.Right)}",
            "=" => $"{Say(binary.Left)} equals {Say(binary.Right)}",
            "<" => $"{Say(binary.Left)} is less than {Say(binary.Right)}",
            ">" => $"{Say(binary.Left)} is greater than {Say(binary.Right)}",
            "<=" => $"{Say(binary.Left)} is at most {Say(binary.Right)}",
            ">=" => $"{Say(binary.Left)} is at least {Say(binary.Right)}",
            _ => ReadableMathFormatter.Format(node)
        },
        UnaryExpression { Operator: "-" } unary => "negative " + Say(unary.Operand),
        FunctionExpression { Name: "sqrt" } function when function.Arguments.Length == 1 => "the square root of " + Say(function.Arguments[0]),
        SymbolExpression symbol when LabEngineBridge.IsInfinity(symbol.Name) => "infinity",
        _ => ReadableMathFormatter.Format(node)
    };

    /// <summary>The model's wording, if it passes the gate and adds no number; otherwise the structural wording.</summary>
    public static async Task<string?> DescribeAsync(LocalRuntime runtime, LabAiConnection connection, string? expression, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        var structural = Describe(expression);
        if (structural is null) return null;
        var reply = await LabModelCall.AskAsync(runtime, connection,
            "Say the expression below in one short plain English sentence. Do not solve it or add any new numbers.",
            expression!, 80, timeout, cancellationToken).ConfigureAwait(false);
        var gate = new LabExplanationGate().Evaluate(reply);
        return gate.Passed && NoNewNumbers(gate.Text, expression!) ? gate.Text : structural;
    }

    private static bool NoNewNumbers(string prose, string expression)
    {
        var allowed = Regex.Matches(expression, @"\d+(?:\.\d+)?", RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250)).Select(match => match.Value).ToHashSet(StringComparer.Ordinal);
        return Regex.Matches(prose, @"\d+(?:\.\d+)?", RegexOptions.CultureInvariant, TimeSpan.FromMilliseconds(250)).All(match => allowed.Contains(match.Value));
    }
}

/// <summary>Suggests a letter for a quantity named in words, from a fixed table of common conventions.</summary>
public static class LabVariableNameSuggester
{
    private static readonly Dictionary<string, string> Conventions = new(StringComparer.OrdinalIgnoreCase)
    {
        ["time"] = "t", ["distance"] = "d", ["speed"] = "v", ["velocity"] = "v", ["rate"] = "r", ["price"] = "p", ["cost"] = "c",
        ["quantity"] = "n", ["count"] = "n", ["number"] = "n", ["area"] = "A", ["length"] = "l", ["width"] = "w", ["height"] = "h",
        ["radius"] = "r", ["mass"] = "m", ["temperature"] = "T", ["angle"] = "theta", ["volume"] = "V", ["force"] = "F", ["age"] = "a"
    };

    public static string? Suggest(string? quantity)
    {
        if (string.IsNullOrWhiteSpace(quantity)) return null;
        foreach (var word in quantity.Split([' ', '-', '_'], StringSplitOptions.RemoveEmptyEntries))
        {
            if (Conventions.TryGetValue(word.Trim(',', '.'), out var name)) return name;
        }

        return null;
    }

    /// <summary>Renames variables in an expression to the given names. Refuses if two quantities would collide.</summary>
    public static string? Apply(string? expression, IReadOnlyDictionary<string, string> names)
    {
        ArgumentNullException.ThrowIfNull(names);
        if (LabEngineBridge.Parse(expression) is not { } node) return null;
        var targets = LabEngineBridge.FreeVariables(node).Select(name => names.TryGetValue(name, out var renamed) ? renamed : name).ToList();
        if (targets.Distinct(StringComparer.Ordinal).Count() != targets.Count) return null;
        return LabEngineBridge.Rename(node, names) is { } renamedNode ? ReadableMathFormatter.Format(renamedNode) : null;
    }
}

public enum LabPreviewState { Pending, Accepted, Discarded }

/// <summary>The card the person sees before anything is used: nothing leaves it until it is accepted.</summary>
public sealed class LabTranslationPreview
{
    public LabTranslationPreview(LabTranslationProposal proposal) => Proposal = proposal ?? throw new ArgumentNullException(nameof(proposal));

    public LabTranslationProposal Proposal { get; private set; }
    public LabPreviewState State { get; private set; } = LabPreviewState.Pending;

    /// <summary>The text to put in the lab, available only after acceptance.</summary>
    public string? AcceptedExpression => State == LabPreviewState.Accepted ? Proposal.Expression : null;

    public bool Accept()
    {
        if (State != LabPreviewState.Pending) return false;
        State = LabPreviewState.Accepted;
        return true;
    }

    public bool Discard()
    {
        if (State != LabPreviewState.Pending) return false;
        State = LabPreviewState.Discarded;
        return true;
    }

    /// <summary>Editing the text keeps the card pending and drops any earlier example result.</summary>
    public bool Edit(string expression)
    {
        if (State != LabPreviewState.Pending || LabEngineBridge.Parse(expression) is null) return false;
        Proposal = Proposal with { Expression = expression.Trim(), Examples = LabExampleStatus.NotChecked };
        return true;
    }

    public void RecordExamples(LabExampleStatus status) => Proposal = Proposal with { Examples = status };
}

public sealed record LabTranslationExample(IReadOnlyDictionary<string, double> Values, double Expected);

/// <summary>Checks a proposal against examples the person gives. The numbers come from the engine; a failure is reported as a failure.</summary>
public static class LabTranslationVerifier
{
    public static LabExampleStatus Check(string expression, IReadOnlyList<LabTranslationExample> examples, double tolerance = 1e-9)
    {
        ArgumentNullException.ThrowIfNull(examples);
        if (LabEngineBridge.Parse(expression) is not { } node || examples.Count == 0) return LabExampleStatus.NotChecked;
        foreach (var example in examples)
        {
            var value = LabEngineBridge.Evaluate(node, example.Values);
            if (value is null || Math.Abs(value.Value - example.Expected) > tolerance * Math.Max(1, Math.Abs(example.Expected))) return LabExampleStatus.Failed;
        }

        return LabExampleStatus.Passed;
    }
}

public enum LabNotationStyle { Readable, Keyboard }

/// <summary>Writes an expression in a chosen notation, and falls back to the readable form if the styled text does not parse back to the same thing.</summary>
public static class LabNotationStyles
{
    public static string? Render(string? expression, LabNotationStyle style)
    {
        if (LabEngineBridge.Parse(expression) is not { } node) return null;
        var readable = ReadableMathFormatter.Format(node);
        if (style == LabNotationStyle.Readable) return readable;
        var keyboard = readable.Replace("×", "*").Replace("·", "*").Replace("÷", "/").Replace("−", "-").Replace("≤", "<=").Replace("≥", ">=").Replace("√", "sqrt");
        return LabEngineBridge.Parse(keyboard) is { } back && ReadableMathFormatter.Format(back) == readable ? keyboard : readable;
    }
}

public sealed record LabTranslationRecord(string Id, DateTimeOffset At, string Phrase, string Expression, LabTranslationOrigin Origin, bool Accepted);

/// <summary>What was translated and what was done with it, kept on this device.</summary>
public sealed class LabTranslationHistory
{
    private readonly LabRecordStore<LabTranslationRecord> _store;
    private readonly Func<DateTimeOffset> _clock;

    public LabTranslationHistory(string? path, Func<DateTimeOffset>? clock = null)
    {
        _store = new(path);
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
    }

    public IReadOnlyList<LabTranslationRecord> Items => _store.Items;

    public LabTranslationRecord Add(LabTranslationProposal proposal, bool accepted)
    {
        var record = new LabTranslationRecord(Guid.NewGuid().ToString("N"), _clock(), proposal.Phrase, proposal.Expression, proposal.Origin, accepted);
        _store.Add(record);
        return record;
    }

    public IReadOnlyList<LabTranslationRecord> Search(string? text)
        => string.IsNullOrWhiteSpace(text) ? _store.Items.Reverse().ToList()
            : _store.Items.Where(item => item.Phrase.Contains(text, StringComparison.OrdinalIgnoreCase) || item.Expression.Contains(text, StringComparison.OrdinalIgnoreCase)).Reverse().ToList();

    public bool Remove(string id) => _store.Remove(item => item.Id == id);

    public void Clear() => _store.Clear();
}
