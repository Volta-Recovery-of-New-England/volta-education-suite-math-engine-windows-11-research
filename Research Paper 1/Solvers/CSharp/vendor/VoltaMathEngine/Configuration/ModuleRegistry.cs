namespace VoltaMathEngine.Configuration;

public sealed record ModuleDescriptor(string Id, string Name, IReadOnlyList<string> DependsOn, bool CanBeDisabled = true, bool IsFeature = false);

/// <summary>One module that a requested change disables, with the module that forced it (null for the one the user chose).</summary>
public sealed record ModuleDisableEffect(string ModuleId, string? BecauseOf, string Explanation);

public sealed record ModuleChangeResult(bool Accepted, IReadOnlySet<string> DisabledModules, IReadOnlyList<ModuleDisableEffect> Effects, string? Rejection);

/// <summary>
/// The modules the application can load, what each depends on, and which can be turned off.
/// A disabled module is not constructed at startup. Disabling a module disables everything
/// that depends on it; enabling one first requires its own dependencies to be enabled.
/// </summary>
public static class ModuleRegistry
{
    public const string Calculator = "calculator";
    public const string Configuration = "configuration";
    public const string Notes = "notes";
    public const string LinkCalculator = "link-calculator";
    public const string Graphing2D = "graphing-2d";
    public const string Graphing3D = "graphing-3d";
    public const string Graphing3DLink2D = "graphing-3d.link-2d";
    public const string Graphing3DExport2D = "graphing-3d.export-2d";
    public const string Geometry = "geometry";
    public const string Statistics = "statistics";
    public const string Finance = "finance";
    public const string MathLab = "math-lab";

    private static readonly ModuleDescriptor[] Descriptors =
    [
        new(Calculator, "Calculator", [], CanBeDisabled: false),
        new(Configuration, "Configuration", [], CanBeDisabled: false),
        new(Notes, "Notes", []),
        new(LinkCalculator, "Link Calculator", []),
        new(Graphing2D, "2D Graphing", []),
        new(Graphing3D, "3D Graphing", [Graphing2D]),
        new(Graphing3DLink2D, "Link 2D", [Graphing3D, Graphing2D], IsFeature: true),
        new(Graphing3DExport2D, "Export 2D", [Graphing3D, Graphing2D], IsFeature: true),
        new(Geometry, "Geometry", [Graphing2D]),
        new(Statistics, "Statistics", []),
        new(Finance, "Finance", []),
        new(MathLab, "Volta Math Lab", [])
    ];

    private static readonly Dictionary<string, ModuleDescriptor> ById = Descriptors.ToDictionary(descriptor => descriptor.Id, StringComparer.Ordinal);

    public static IReadOnlyList<ModuleDescriptor> All => Descriptors;

    /// <summary>The modules a person chooses between: not protected, and not a feature inside another module.</summary>
    public static IReadOnlyList<ModuleDescriptor> Toggleable => Descriptors.Where(descriptor => descriptor.CanBeDisabled && !descriptor.IsFeature).ToArray();

    public static ModuleDescriptor Get(string id) => ById.TryGetValue(id, out var descriptor) ? descriptor : throw new ArgumentException($"Unknown module '{id}'.", nameof(id));

    public static bool IsEnabled(IReadOnlySet<string> disabled, string id)
    {
        ArgumentNullException.ThrowIfNull(disabled);
        var descriptor = Get(id);
        if (disabled.Contains(id)) return false;
        return descriptor.DependsOn.All(dependency => IsEnabled(disabled, dependency));
    }

    /// <summary>Disables <paramref name="moduleId"/> and every module that depends on it, directly or through another.</summary>
    public static ModuleChangeResult Disable(IReadOnlySet<string> disabled, string moduleId)
    {
        ArgumentNullException.ThrowIfNull(disabled);
        var module = ById.GetValueOrDefault(moduleId);
        if (module is null) return Reject(disabled, $"Unknown module '{moduleId}'.");
        if (!module.CanBeDisabled) return Reject(disabled, $"{module.Name} cannot be disabled.");
        var result = new HashSet<string>(disabled, StringComparer.Ordinal);
        var effects = new List<ModuleDisableEffect>();
        if (result.Add(moduleId)) effects.Add(new(moduleId, null, $"{module.Name} is disabled."));
        var added = true;
        while (added)
        {
            added = false;
            foreach (var candidate in Descriptors)
            {
                if (result.Contains(candidate.Id)) continue;
                var cause = candidate.DependsOn.FirstOrDefault(result.Contains);
                if (cause is null) continue;
                result.Add(candidate.Id);
                effects.Add(new(candidate.Id, cause, $"{candidate.Name} needs {Get(cause).Name}, which is disabled."));
                added = true;
            }
        }
        return new(true, result, effects, null);
    }

    /// <summary>Enables <paramref name="moduleId"/>. Refused while a module it depends on is still disabled.</summary>
    public static ModuleChangeResult Enable(IReadOnlySet<string> disabled, string moduleId)
    {
        ArgumentNullException.ThrowIfNull(disabled);
        var module = ById.GetValueOrDefault(moduleId);
        if (module is null) return Reject(disabled, $"Unknown module '{moduleId}'.");
        var blocked = module.DependsOn.FirstOrDefault(dependency => !IsEnabled(disabled, dependency));
        if (blocked is not null) return Reject(disabled, $"{module.Name} needs {Get(blocked).Name}, which is disabled.");
        var result = new HashSet<string>(disabled, StringComparer.Ordinal);
        result.Remove(moduleId);
        return new(true, result, [], null);
    }

    /// <summary>For each module, why it is unavailable right now (empty when it is available).</summary>
    public static IReadOnlyDictionary<string, string> Explain(IReadOnlySet<string> disabled)
    {
        ArgumentNullException.ThrowIfNull(disabled);
        var reasons = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var descriptor in Descriptors)
        {
            if (disabled.Contains(descriptor.Id)) { reasons[descriptor.Id] = $"{descriptor.Name} is disabled."; continue; }
            var cause = descriptor.DependsOn.FirstOrDefault(dependency => !IsEnabled(disabled, dependency));
            if (cause is not null) reasons[descriptor.Id] = $"{descriptor.Name} needs {Get(cause).Name}, which is disabled.";
        }
        return reasons;
    }

    /// <summary>Problems with a stored or imported set: unknown ids, protected modules, or a dependent left on without its dependency.</summary>
    public static IReadOnlyList<string> ValidateDisabledSet(IReadOnlySet<string>? disabled)
    {
        if (disabled is null) return ["The disabled module list is missing."];
        var problems = new List<string>();
        foreach (var id in disabled)
        {
            if (!ById.TryGetValue(id, out var descriptor)) problems.Add($"Unknown module '{id}'.");
            else if (!descriptor.CanBeDisabled) problems.Add($"{descriptor.Name} cannot be disabled.");
        }
        return problems;
    }

    /// <summary>Applies the dependency cascade to a set so a stored or imported list is always self-consistent.</summary>
    public static IReadOnlySet<string> Normalize(IReadOnlySet<string> disabled)
    {
        IReadOnlySet<string> current = new HashSet<string>(disabled.Where(ById.ContainsKey).Where(id => ById[id].CanBeDisabled), StringComparer.Ordinal);
        foreach (var id in current.ToArray()) current = Disable(current, id).DisabledModules;
        return current;
    }

    private static ModuleChangeResult Reject(IReadOnlySet<string> disabled, string reason) => new(false, disabled, [], reason);
}
