namespace VoltaMathEngine.Ui;

public sealed record AccessibilityContract(string AutomationId, string Name, string Role, bool IsFocusable, bool HasVisibleFocus, bool IsEnabled, double Scale)
{
    public IReadOnlyList<string> Validate()
    {
        var issues = new List<string>();
        if (string.IsNullOrWhiteSpace(AutomationId)) issues.Add("automation-id-required");
        if (string.IsNullOrWhiteSpace(Name)) issues.Add("accessible-name-required");
        if (string.IsNullOrWhiteSpace(Role)) issues.Add("role-required");
        if (IsFocusable && !HasVisibleFocus) issues.Add("focus-indicator-required");
        if (Scale is < 1 or > 4 || double.IsNaN(Scale)) issues.Add("scale-out-of-range");
        return issues;
    }
}

public sealed record AdaptiveAccessibilityResult(IReadOnlyList<AccessibilityContract> Controls, IReadOnlyList<string> Issues)
{
    public bool IsValid => Issues.Count == 0;
}

public static class AccessibilityContractValidator
{
    public static AdaptiveAccessibilityResult Validate(IEnumerable<AccessibilityContract> controls)
    {
        var list = controls?.ToArray() ?? throw new ArgumentNullException(nameof(controls));
        var issues = list.SelectMany(control => control.Validate().Select(issue => $"{control.AutomationId}:{issue}")).ToList();
        var duplicates = list.GroupBy(control => control.AutomationId, StringComparer.Ordinal).Where(group => group.Key.Length == 0 || group.Count() > 1).Select(group => $"{group.Key}:duplicate-automation-id");
        issues.AddRange(duplicates);
        return new(list, issues);
    }
}
