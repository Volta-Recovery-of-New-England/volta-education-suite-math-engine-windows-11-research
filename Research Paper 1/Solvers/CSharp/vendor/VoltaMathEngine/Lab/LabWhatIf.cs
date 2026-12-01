using System.Globalization;
using System.Text;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Lab;

/// <summary>Whether the engine produced a value for a scenario. Nothing in the what-if lab computes a value itself.</summary>
public enum LabWhatIfStatus
{
    EngineValue,
    NotEvaluable
}

/// <summary>One engine result for one set of parameter values.</summary>
public sealed record LabWhatIfOutcome(double? Value, LabWhatIfStatus Status)
{
    public string Display => LabWhatIfFormat.Value(Value);
}

public static class LabWhatIfFormat
{
    public static string Value(double? value) => value is { } number ? number.ToString("0.######", CultureInfo.InvariantCulture) : "not evaluable";

    public static string StatusText(LabWhatIfStatus status) => status == LabWhatIfStatus.EngineValue ? "engine value" : "not evaluable";

    public static string Inputs(IReadOnlyDictionary<string, double> values)
        => string.Join(", ", values.OrderBy(pair => pair.Key, StringComparer.Ordinal).Select(pair => pair.Key + " = " + Value(pair.Value)));

    internal static string Csv(string text) => text.Contains(',') || text.Contains('"') || text.Contains('\n') ? "\"" + text.Replace("\"", "\"\"", StringComparison.Ordinal) + "\"" : text;
}

/// <summary>The one place a what-if value is asked for: it parses once and asks the engine for each point.</summary>
public sealed class LabWhatIfModel
{
    private readonly ExpressionNode _expression;

    private LabWhatIfModel(string text, ExpressionNode expression, string? output, bool difference)
    {
        Text = text;
        _expression = expression;
        Output = output;
        IsDifference = difference;
        Parameters = LabEngineBridge.FreeVariables(expression);
    }

    public string Text { get; }

    public IReadOnlyList<string> Parameters { get; }

    /// <summary>For a rule such as y = 3x + 4, the name on the left. It is the result, not a slider.</summary>
    public string? Output { get; }

    /// <summary>True when the text was an equation with no single result letter, so the result is left side minus right side.</summary>
    public bool IsDifference { get; }

    public static LabWhatIfModel? Create(string? text)
    {
        if (LabEngineBridge.Parse(text) is not { } expression) return null;
        if (expression is BinaryExpression { Operator: "=" } equation)
        {
            if (Lone(equation.Left, equation.Right) is { } leftName) return new(text!.Trim(), equation.Right, leftName, false);
            if (Lone(equation.Right, equation.Left) is { } rightName) return new(text!.Trim(), equation.Left, rightName, false);
            return new(text!.Trim(), new BinaryExpression("-", equation.Left, equation.Right), null, true);
        }

        return new(text!.Trim(), expression, null, false);
    }

    /// <summary>The name when one side is a single letter that the other side does not use.</summary>
    private static string? Lone(ExpressionNode side, ExpressionNode other)
        => side is SymbolExpression symbol && !LabEngineBridge.IsKnownConstant(symbol.Name) && !LabEngineBridge.FreeVariables(other).Contains(symbol.Name, StringComparer.Ordinal) ? symbol.Name : null;

    public LabWhatIfOutcome Evaluate(IReadOnlyDictionary<string, double> values)
    {
        ArgumentNullException.ThrowIfNull(values);
        var value = LabEngineBridge.Evaluate(_expression, values);
        return new LabWhatIfOutcome(value, value is null ? LabWhatIfStatus.NotEvaluable : LabWhatIfStatus.EngineValue);
    }
}

/// <summary>A parameter slider with a defined range and step. A typed value is accepted only inside the range.</summary>
public sealed class LabParameterSlider
{
    public LabParameterSlider(string name, double minimum, double maximum, double step, double value)
    {
        if (!(maximum > minimum) || !(step > 0)) throw new ArgumentException("A slider needs a range and a positive step.");
        Name = name;
        Minimum = minimum;
        Maximum = maximum;
        Step = step;
        Value = Math.Clamp(value, minimum, maximum);
    }

    public string Name { get; }

    public double Minimum { get; }

    public double Maximum { get; }

    public double Step { get; }

    public double Value { get; private set; }

    /// <summary>Moves the slider: the value is snapped to the nearest step and kept inside the range.</summary>
    public double Move(double position)
    {
        var snapped = Minimum + Math.Round((position - Minimum) / Step) * Step;
        Value = Math.Clamp(Math.Round(snapped, 10), Minimum, Maximum);
        return Value;
    }

    /// <summary>Accepts an exact typed value, which need not sit on a step. Refuses one outside the range.</summary>
    public bool SetExact(double value)
    {
        if (!double.IsFinite(value) || value < Minimum || value > Maximum) return false;
        Value = value;
        return true;
    }
}

/// <summary>Sliders for every parameter of an expression. Each change asks the engine again.</summary>
public sealed class LabSliderPanel
{
    private readonly LabWhatIfModel _model;
    private readonly List<LabParameterSlider> _sliders = [];

    public LabSliderPanel(LabWhatIfModel model, double minimum = -10, double maximum = 10, double step = 1)
    {
        _model = model;
        foreach (var name in model.Parameters)
        {
            var slider = new LabParameterSlider(name, minimum, maximum, step, Math.Clamp(1, minimum, maximum));
            slider.Move(slider.Value);
            _sliders.Add(slider);
        }
    }

    public IReadOnlyList<LabParameterSlider> Sliders => _sliders;

    public LabParameterSlider? Slider(string name) => _sliders.Find(slider => slider.Name == name);

    public IReadOnlyDictionary<string, double> Values => _sliders.ToDictionary(slider => slider.Name, slider => slider.Value, StringComparer.Ordinal);

    public LabWhatIfOutcome Current() => _model.Evaluate(Values);
}

public sealed record LabSweepRow(double Input, LabWhatIfOutcome Outcome);

/// <summary>The result of a sweep. Points the engine could not evaluate stay in the table and are marked.</summary>
public sealed record LabSweepTable(string Expression, string Parameter, IReadOnlyList<LabSweepRow> Rows, int Planned, bool Stopped)
{
    public int NotEvaluable => Rows.Count(row => row.Outcome.Status == LabWhatIfStatus.NotEvaluable);

    /// <summary>Points ready to graph. Unevaluable points are left out of the line, not guessed.</summary>
    public IReadOnlyList<(double X, double Y)> GraphPoints => [.. Rows.Where(row => row.Outcome.Value is not null).Select(row => (row.Input, row.Outcome.Value!.Value))];

    public string ToCsv()
    {
        var builder = new StringBuilder();
        builder.AppendLine(LabWhatIfFormat.Csv(Parameter) + ",value,status");
        foreach (var row in Rows)
        {
            builder.AppendLine(LabWhatIfFormat.Value(row.Input) + "," + (row.Outcome.Value is { } value ? LabWhatIfFormat.Value(value) : string.Empty) + "," + LabWhatIfFormat.StatusText(row.Outcome.Status));
        }

        return builder.ToString();
    }
}

/// <summary>Evaluates an expression at every point of a range through the engine, reports progress and can be stopped.</summary>
public static class LabSweepRunner
{
    public const int MaxPoints = 100_000;

    public static LabSweepTable? Run(LabWhatIfModel model, string parameter, double from, double to, double step, IReadOnlyDictionary<string, double>? fixedValues = null, Action<int, int>? progress = null, CancellationToken cancellation = default)
    {
        ArgumentNullException.ThrowIfNull(model);
        if (!model.Parameters.Contains(parameter, StringComparer.Ordinal) || !double.IsFinite(from) || !double.IsFinite(to) || !(step > 0) || to < from) return null;
        var planned = (int)Math.Floor((to - from) / step + 1e-9) + 1;
        if (planned > MaxPoints) return null;
        var rows = new List<LabSweepRow>(planned);
        var stopped = false;
        for (var index = 0; index < planned; index++)
        {
            if (cancellation.IsCancellationRequested)
            {
                stopped = true;
                break;
            }

            var input = Math.Round(from + index * step, 10);
            var values = new Dictionary<string, double>(fixedValues ?? new Dictionary<string, double>(), StringComparer.Ordinal) { [parameter] = input };
            rows.Add(new LabSweepRow(input, model.Evaluate(values)));
            progress?.Invoke(index + 1, planned);
        }

        return new LabSweepTable(model.Text, parameter, rows, planned, stopped);
    }
}

/// <summary>A saved scenario: the expression, the inputs and the result it produced when saved.</summary>
public sealed record LabScenarioSnapshot(string Name, string Expression, Dictionary<string, double> Values, double? SavedValue, DateTimeOffset SavedAt);

/// <summary>A snapshot brought back. The value shown is the engine's value now, and the saved one is kept beside it.</summary>
public sealed record LabRestoredScenario(LabScenarioSnapshot Snapshot, LabWhatIfOutcome Current)
{
    public bool ResultChanged => Snapshot.SavedValue != Current.Value;
}

public sealed class LabScenarioBook
{
    private readonly LabRecordStore<LabScenarioSnapshot> _store;

    public LabScenarioBook(string? path) => _store = new LabRecordStore<LabScenarioSnapshot>(path);

    public IReadOnlyList<LabScenarioSnapshot> Snapshots => _store.Items;

    /// <summary>Records the inputs and the result the engine gives right now. A name that already exists is replaced.</summary>
    public LabScenarioSnapshot? Save(string name, LabWhatIfModel model, IReadOnlyDictionary<string, double> values, DateTimeOffset? at = null)
    {
        if (string.IsNullOrWhiteSpace(name)) return null;
        var snapshot = new LabScenarioSnapshot(name.Trim(), model.Text, new Dictionary<string, double>(values, StringComparer.Ordinal), model.Evaluate(values).Value, at ?? DateTimeOffset.Now);
        _store.Remove(item => string.Equals(item.Name, snapshot.Name, StringComparison.OrdinalIgnoreCase));
        _store.Add(snapshot);
        return snapshot;
    }

    public LabScenarioSnapshot? Find(string name)
    {
        foreach (var item in _store.Items)
        {
            if (string.Equals(item.Name, name, StringComparison.OrdinalIgnoreCase)) return item;
        }

        return null;
    }

    public bool Delete(string name) => _store.Remove(item => string.Equals(item.Name, name, StringComparison.OrdinalIgnoreCase));

    /// <summary>Runs the engine again on the saved inputs, so the result matches the current engine version.</summary>
    public LabRestoredScenario? Restore(string name)
    {
        if (Find(name) is not { } snapshot || LabWhatIfModel.Create(snapshot.Expression) is not { } model) return null;
        return new LabRestoredScenario(snapshot, model.Evaluate(snapshot.Values));
    }
}

public sealed record LabComparisonColumn(string Name, string Expression, IReadOnlyDictionary<string, double> Values, LabWhatIfOutcome Outcome);

public sealed record LabComparisonRow(string Label, IReadOnlyList<string> Cells, bool Differs);

/// <summary>Scenarios side by side. Rows mark where values differ, and no column is ever called better.</summary>
public sealed class LabComparison
{
    public LabComparison(IReadOnlyList<LabComparisonColumn> columns)
    {
        Columns = columns;
        var names = columns.SelectMany(column => column.Values.Keys).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();
        var rows = new List<LabComparisonRow> { Row("Expression", columns.Select(column => column.Expression).ToList()) };
        foreach (var name in names) rows.Add(Row(name, columns.Select(column => column.Values.TryGetValue(name, out var value) ? LabWhatIfFormat.Value(value) : "-").ToList()));
        rows.Add(Row("Result", columns.Select(column => column.Outcome.Display).ToList()));
        rows.Add(Row("Status", columns.Select(column => LabWhatIfFormat.StatusText(column.Outcome.Status)).ToList()));
        Rows = rows;
    }

    public IReadOnlyList<LabComparisonColumn> Columns { get; }

    public IReadOnlyList<LabComparisonRow> Rows { get; }

    public static LabComparison? FromSnapshots(IEnumerable<LabScenarioSnapshot> snapshots)
    {
        var columns = new List<LabComparisonColumn>();
        foreach (var snapshot in snapshots)
        {
            if (LabWhatIfModel.Create(snapshot.Expression) is not { } model) return null;
            columns.Add(new LabComparisonColumn(snapshot.Name, snapshot.Expression, snapshot.Values, model.Evaluate(snapshot.Values)));
        }

        return columns.Count >= 2 ? new LabComparison(columns) : null;
    }

    private static LabComparisonRow Row(string label, List<string> cells) => new(label, cells, cells.Distinct(StringComparer.Ordinal).Count() > 1);
}

public sealed record LabScenarioChange(string Name, string? Before, string? After);

public sealed record LabScenarioDiff(IReadOnlyList<LabScenarioChange> InputChanges, IReadOnlyList<LabScenarioChange> ResultChanges)
{
    public bool IsEmpty => InputChanges.Count == 0 && ResultChanges.Count == 0;

    /// <summary>Compares two saved snapshots by their recorded values. The engine is not asked again.</summary>
    public static LabScenarioDiff Compare(LabScenarioSnapshot older, LabScenarioSnapshot newer)
    {
        var inputs = new List<LabScenarioChange>();
        if (!string.Equals(older.Expression, newer.Expression, StringComparison.Ordinal)) inputs.Add(new LabScenarioChange("expression", older.Expression, newer.Expression));
        foreach (var name in older.Values.Keys.Union(newer.Values.Keys, StringComparer.Ordinal).Order(StringComparer.Ordinal))
        {
            double? before = older.Values.TryGetValue(name, out var oldValue) ? oldValue : null;
            double? after = newer.Values.TryGetValue(name, out var newValue) ? newValue : null;
            if (before != after) inputs.Add(new LabScenarioChange(name, before is null ? null : LabWhatIfFormat.Value(before), after is null ? null : LabWhatIfFormat.Value(after)));
        }

        var results = new List<LabScenarioChange>();
        if (older.SavedValue != newer.SavedValue) results.Add(new LabScenarioChange("result", LabWhatIfFormat.Value(older.SavedValue), LabWhatIfFormat.Value(newer.SavedValue)));
        return new LabScenarioDiff(inputs, results);
    }
}

public sealed record LabSensitivityEntry(string Parameter, double? Influence, bool IsLargest);

/// <summary>An estimate of which parameters move the result most, measured by nudging each one and asking the engine.</summary>
public sealed record LabSensitivity(IReadOnlyList<LabSensitivityEntry> Entries)
{
    public const string Method = "Each parameter is nudged up and down by a small amount and the engine is asked again. The size of the change in the result is scaled to the parameter's size.";

    public const string Note = "Approximate. This ranking is an estimate and not an exact measure.";

    public bool IsApproximate => true;

    public static LabSensitivity? Measure(LabWhatIfModel model, IReadOnlyDictionary<string, double> values)
    {
        ArgumentNullException.ThrowIfNull(model);
        var influences = new List<(string Name, double? Influence)>();
        foreach (var name in model.Parameters)
        {
            if (!values.TryGetValue(name, out var center)) return null;
            var scale = Math.Max(1, Math.Abs(center));
            var nudge = scale * 1e-4;
            var up = new Dictionary<string, double>(values, StringComparer.Ordinal) { [name] = center + nudge };
            var down = new Dictionary<string, double>(values, StringComparer.Ordinal) { [name] = center - nudge };
            var high = model.Evaluate(up).Value;
            var low = model.Evaluate(down).Value;
            influences.Add((name, high is { } top && low is { } bottom ? Math.Abs(top - bottom) / (2 * nudge) * scale : null));
        }

        var largest = influences.Where(item => item.Influence is not null).Select(item => item.Influence!.Value).DefaultIfEmpty(0).Max();
        var entries = influences
            .OrderByDescending(item => item.Influence ?? -1)
            .Select(item => new LabSensitivityEntry(item.Name, item.Influence, item.Influence is { } value && largest > 0 && value >= largest * 0.5))
            .ToList();
        return new LabSensitivity(entries);
    }
}

public sealed record LabOutcomeRow(string Label, IReadOnlyDictionary<string, double> Values, LabWhatIfOutcome Outcome);

/// <summary>A grid of scenario results, one row per scenario. Sorting and filtering reorder what is held and never recalculate.</summary>
public sealed class LabOutcomeTable
{
    public LabOutcomeTable(IReadOnlyList<LabOutcomeRow> rows) => Rows = rows;

    public IReadOnlyList<LabOutcomeRow> Rows { get; }

    public static LabOutcomeTable FromSweep(LabSweepTable sweep)
        => new([.. sweep.Rows.Select(row => new LabOutcomeRow(LabWhatIfFormat.Value(row.Input), new Dictionary<string, double> { [sweep.Parameter] = row.Input }, row.Outcome))]);

    public static LabOutcomeTable FromScenarios(LabWhatIfModel model, IEnumerable<(string Label, IReadOnlyDictionary<string, double> Values)> scenarios)
        => new([.. scenarios.Select(item => new LabOutcomeRow(item.Label, item.Values, model.Evaluate(item.Values)))]);

    /// <summary>Sorts by a column: the label, a parameter name or "result". Rows without a value go last.</summary>
    public LabOutcomeTable SortBy(string column, bool descending = false)
    {
        double? Key(LabOutcomeRow row) => column == "result" ? row.Outcome.Value : row.Values.TryGetValue(column, out var value) ? value : null;
        if (column == "label") return new LabOutcomeTable([.. (descending ? Rows.OrderByDescending(row => row.Label, StringComparer.OrdinalIgnoreCase) : Rows.OrderBy(row => row.Label, StringComparer.OrdinalIgnoreCase))]);
        var withKey = Rows.Where(row => Key(row) is not null);
        var ordered = descending ? withKey.OrderByDescending(row => Key(row)!.Value) : withKey.OrderBy(row => Key(row)!.Value);
        return new LabOutcomeTable([.. ordered, .. Rows.Where(row => Key(row) is null)]);
    }

    public LabOutcomeTable Filter(Func<LabOutcomeRow, bool> keep) => new([.. Rows.Where(keep)]);

    public LabOutcomeTable OnlyEvaluable() => Filter(row => row.Outcome.Status == LabWhatIfStatus.EngineValue);

    public string ToCsv()
    {
        var names = Rows.SelectMany(row => row.Values.Keys).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();
        var builder = new StringBuilder();
        builder.AppendLine(string.Join(",", ["scenario", .. names.Select(LabWhatIfFormat.Csv), "result", "status"]));
        foreach (var row in Rows)
        {
            builder.AppendLine(string.Join(",", [LabWhatIfFormat.Csv(row.Label), .. names.Select(name => row.Values.TryGetValue(name, out var value) ? LabWhatIfFormat.Value(value) : string.Empty), row.Outcome.Value is { } result ? LabWhatIfFormat.Value(result) : string.Empty, LabWhatIfFormat.StatusText(row.Outcome.Status)]));
        }

        return builder.ToString();
    }
}

public enum LabThresholdDirection
{
    AtOrAbove,
    AtOrBelow
}

/// <summary>Where a result first crosses a level. Always approximate, and honest about the range it searched.</summary>
public sealed record LabThresholdResult(bool Found, double? At, double From, double To, double Level, LabThresholdDirection Direction, int Skipped, string Note)
{
    public bool IsApproximate => true;
}

public static class LabThresholdFinder
{
    private const int Samples = 400;
    private const int Refinements = 60;

    public static LabThresholdResult? Find(LabWhatIfModel model, string parameter, double from, double to, double level, LabThresholdDirection direction, IReadOnlyDictionary<string, double>? fixedValues = null)
    {
        ArgumentNullException.ThrowIfNull(model);
        if (!model.Parameters.Contains(parameter, StringComparer.Ordinal) || !double.IsFinite(from) || !double.IsFinite(to) || !(to > from) || !double.IsFinite(level)) return null;
        double? Probe(double x)
        {
            var values = new Dictionary<string, double>(fixedValues ?? new Dictionary<string, double>(), StringComparer.Ordinal) { [parameter] = x };
            return model.Evaluate(values).Value;
        }

        bool Hit(double value) => direction == LabThresholdDirection.AtOrAbove ? value >= level : value <= level;
        double? previousX = null;
        var skipped = 0;
        for (var index = 0; index <= Samples; index++)
        {
            var x = from + (to - from) * index / Samples;
            if (Probe(x) is not { } value)
            {
                skipped++;
                continue;
            }

            if (!Hit(value))
            {
                previousX = x;
                continue;
            }

            if (previousX is not { } before) return new LabThresholdResult(true, x, from, to, level, direction, skipped, "Already past the level at the start of the range.");
            var low = before;
            var high = x;
            for (var step = 0; step < Refinements; step++)
            {
                var middle = (low + high) / 2;
                if (Probe(middle) is { } mid && Hit(mid)) high = middle;
                else low = middle;
            }

            return new LabThresholdResult(true, high, from, to, level, direction, skipped, "Found by searching the range and narrowing the first crossing.");
        }

        return new LabThresholdResult(false, null, from, to, level, direction, skipped, "No crossing was found in this range.");
    }
}

/// <summary>The user's own prediction and note. The lab never judges the hypothesis or writes the outcome.</summary>
public sealed record LabHypothesisCard(string Id, string Hypothesis, string Planned, string Outcome, DateTimeOffset CreatedAt);

public sealed class LabHypothesisBook
{
    private readonly LabRecordStore<LabHypothesisCard> _store;

    public LabHypothesisBook(string? path) => _store = new LabRecordStore<LabHypothesisCard>(path);

    public IReadOnlyList<LabHypothesisCard> Cards => _store.Items;

    public LabHypothesisCard? Add(string hypothesis, string planned, DateTimeOffset? at = null)
    {
        if (string.IsNullOrWhiteSpace(hypothesis)) return null;
        var card = new LabHypothesisCard(Guid.NewGuid().ToString("N"), hypothesis.Trim(), planned.Trim(), string.Empty, at ?? DateTimeOffset.Now);
        _store.Add(card);
        return card;
    }

    public bool SetOutcome(string id, string outcome) => _store.Replace(card => card.Id == id, card => card with { Outcome = outcome.Trim() });

    public bool Delete(string id) => _store.Remove(card => card.Id == id);
}

/// <summary>A comparison report built from recorded values only, so it never recalculates. It writes only where the user chose.</summary>
public static class LabComparisonReport
{
    public static string Build(string title, LabComparison comparison, LabHypothesisCard? hypothesis = null)
    {
        ArgumentNullException.ThrowIfNull(comparison);
        var builder = new StringBuilder();
        builder.AppendLine(string.IsNullOrWhiteSpace(title) ? "Comparison" : title.Trim());
        builder.AppendLine(new string('=', Math.Max(10, (string.IsNullOrWhiteSpace(title) ? "Comparison" : title.Trim()).Length)));
        if (hypothesis is not null)
        {
            builder.AppendLine("Hypothesis: " + hypothesis.Hypothesis);
            if (hypothesis.Planned.Length > 0) builder.AppendLine("Planned: " + hypothesis.Planned);
            builder.AppendLine("Outcome noted: " + (hypothesis.Outcome.Length > 0 ? hypothesis.Outcome : "(none yet)"));
            builder.AppendLine();
        }

        builder.AppendLine("Scenarios: " + string.Join(", ", comparison.Columns.Select(column => column.Name)));
        builder.AppendLine();
        foreach (var row in comparison.Rows)
        {
            builder.Append(row.Label).Append(": ").Append(string.Join(" | ", row.Cells)).AppendLine(row.Differs ? "  (differs)" : string.Empty);
        }

        builder.AppendLine();
        builder.AppendLine("Values are the engine's results as recorded. Nothing was recalculated for this report.");
        return builder.ToString();
    }

    /// <summary>Writes the report to the path the user picked. An empty path or a failed write returns false.</summary>
    public static bool Export(string? chosenPath, string report)
    {
        if (string.IsNullOrWhiteSpace(chosenPath)) return false;
        try
        {
            File.WriteAllText(chosenPath, report);
            return true;
        }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
        {
            return false;
        }
    }
}
