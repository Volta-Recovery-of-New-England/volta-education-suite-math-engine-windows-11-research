namespace VoltaMathEngine.Ai;

public sealed record ToolInvocationResult(bool IsSuccess, string? Value, string? Diagnostic);
public static class ToolArgumentValidator
{
    public static ToolInvocationResult Validate(MathToolContract contract, IReadOnlyDictionary<string, string> arguments, IReadOnlySet<string> capabilities)
    {
        try { contract.Validate(); } catch (ArgumentException error) { return new(false, null, $"invalid-contract:{error.Message}"); }
        if (!capabilities.Contains(contract.Capability)) return new(false, null, "capability-denied");
        var fields = contract.Arguments.ToDictionary(field => field.Name, StringComparer.Ordinal);
        if (arguments.Keys.Any(key => !fields.ContainsKey(key))) return new(false, null, "unknown-argument");
        foreach (var field in contract.Arguments)
        {
            if (!arguments.TryGetValue(field.Name, out var value))
            {
                if (field.Required) return new(false, null, $"missing-argument:{field.Name}");
                continue;
            }
            if (field.MaxLength is int max && value.Length > max) return new(false, null, $"argument-too-large:{field.Name}");
            if (field.Type.Equals("canonical-expression", StringComparison.Ordinal) && !value.Contains('(')) return new(false, null, $"invalid-expression:{field.Name}");
            decimal number = 0;
            if (field.Type is "integer" or "number" && !decimal.TryParse(value, System.Globalization.NumberStyles.Number, System.Globalization.CultureInfo.InvariantCulture, out number)) return new(false, null, $"invalid-number:{field.Name}");
            if (field.Type is "integer" && decimal.Truncate(number) != number) return new(false, null, $"invalid-integer:{field.Name}");
            if (field.Minimum is decimal minimum && number < minimum || field.Maximum is decimal maximum && number > maximum) return new(false, null, $"number-out-of-range:{field.Name}");
        }
        return new(true, null, null);
    }
}
public sealed record RegisteredMathTool(MathToolContract Contract, Func<IReadOnlyDictionary<string, string>, ToolInvocationResult> Handler)
{
    public RegisteredMathTool Validate()
    {
        Contract.Validate();
        if (Handler is null) throw new ArgumentNullException(nameof(Handler));
        return this;
    }
}
public sealed class MathToolRegistry
{
    private readonly Dictionary<string, RegisteredMathTool> _tools = new(StringComparer.Ordinal);
    public void Register(RegisteredMathTool tool)
    {
        tool.Validate();
        if (!_tools.TryAdd(tool.Contract.Id, tool)) throw new InvalidOperationException($"Tool '{tool.Contract.Id}' is already registered.");
    }
    public bool TryResolve(string id, out RegisteredMathTool? tool) => _tools.TryGetValue(id, out tool);
    public IReadOnlyList<MathToolContract> Inventory(string? capability = null) => _tools.Values
        .Where(tool => capability is null || tool.Contract.Capability.Equals(capability, StringComparison.Ordinal))
        .OrderBy(tool => tool.Contract.Id, StringComparer.Ordinal).Select(tool => tool.Contract).ToArray();
    public ToolInvocationResult Execute(string id, IReadOnlyDictionary<string, string> arguments)
        => Execute(id, arguments, new HashSet<string>(StringComparer.Ordinal));
    public ToolInvocationResult Execute(string id, IReadOnlyDictionary<string, string> arguments, IReadOnlySet<string> capabilities)
    {
        if (!_tools.TryGetValue(id, out var tool)) return new(false, null, "Tool is not registered.");
        var validation = ToolArgumentValidator.Validate(tool.Contract, arguments, capabilities);
        if (!validation.IsSuccess) return validation;
        return tool.Handler(arguments);
    }
}
