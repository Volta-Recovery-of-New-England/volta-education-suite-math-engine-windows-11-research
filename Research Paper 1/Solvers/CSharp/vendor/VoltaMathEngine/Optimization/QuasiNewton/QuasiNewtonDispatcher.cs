using System.Collections.Immutable;

namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>One method the dispatcher can run, with the options it accepts.</summary>
internal sealed record QuasiNewtonMethod(string Name, string Description, ImmutableArray<string> Options, bool Bounded);

/// <summary>The run, which method ran, and why that method was chosen.</summary>
internal sealed record QuasiNewtonDispatch(QuasiNewtonResult Result, string Method, bool Automatic, int SwitchDimension, string Selection);

/// <summary>
/// Picks and runs a quasi-Newton method. Methods are registered by name with the options each accepts; an option a method does not accept, a repeated
/// option or a value of the wrong kind is refused before any evaluation, never ignored. Without a named method the rule is: bounds present → lbfgsb;
/// otherwise more than the switch dimension of variables → lbfgs; otherwise bfgs. The switch dimension (default 100, at most 256, the largest problem
/// dense BFGS accepts) is reported with the choice. The status of the run is passed through unchanged, so the result is never stronger than the run.
/// </summary>
internal static class QuasiNewtonDispatcher
{
    private static readonly ImmutableArray<string> Shared = ["epsilon", "c1", "c2", "gtol", "ftol", "xtol", "window", "maxiter", "maxeval", "lsmaxeval"];

    private static readonly ImmutableHashSet<string> Integers = ["m", "window", "maxiter", "maxeval", "lsmaxeval", "threshold"];

    internal static ImmutableArray<QuasiNewtonMethod> Methods { get; } =
    [
        new(LimitedMemoryBfgs.DenseName, "full-memory BFGS: a dense inverse-Hessian approximation, for at most 256 variables", Shared, false),
        new(LimitedMemoryBfgs.LimitedName, "L-BFGS: the two-loop direction from the last m curvature pairs", ["m", .. Shared], false),
        new(LimitedMemoryBfgs.BoundedName, "L-BFGS-B: L-BFGS with lower and upper bounds on the variables", ["m", .. Shared], true),
    ];

    /// <summary>The automatic choice and the sentence that explains it.</summary>
    internal static (string Method, string Reason) Select(int dimension, bool bounded, int switchDimension)
    {
        if (bounded) return (LimitedMemoryBfgs.BoundedName, "bounds were given, so the bounded method was chosen");
        return dimension > switchDimension
            ? (LimitedMemoryBfgs.LimitedName, $"{dimension} variables exceed the switch dimension {switchDimension}, so L-BFGS was chosen")
            : (LimitedMemoryBfgs.DenseName, $"{dimension} variables do not exceed the switch dimension {switchDimension}, so full-memory BFGS was chosen");
    }

    /// <summary>
    /// Runs <paramref name="method"/> (null or "auto" for the automatic choice) with options given as name-value pairs. Bounds are separate, since they
    /// are vectors; infinite entries leave a side free.
    /// </summary>
    internal static QuasiNewtonDispatch Run(Func<double[], ObjectiveValue?>? objective, double[] start, string? method, IReadOnlyList<KeyValuePair<string, double>> options, double[]? lower = null, double[]? upper = null)
    {
        var automatic = method is null || method == "auto";
        var bounded = lower is not null || upper is not null;
        var defaults = new QuasiNewtonOptions();
        var threshold = defaults.SwitchDimension;
        var name = method ?? "auto";

        QuasiNewtonDispatch Refuse(string code, string detail, QuasiNewtonOptions? used = null) =>
            new(QuasiNewtonResult.Refusal(name, code, detail, used ?? defaults), name, automatic, threshold, automatic ? "no method was chosen" : "the method was named in the call");

        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (key, value) in options)
        {
            if (!seen.Add(key)) return Refuse(QuasiNewtonCodes.InvalidOption, $"the option {key} is given more than once");
            if (!double.IsFinite(value)) return Refuse(QuasiNewtonCodes.InvalidOption, $"the option {key} must be a finite number");
            if (Integers.Contains(key) && (value != Math.Floor(value) || Math.Abs(value) > int.MaxValue)) return Refuse(QuasiNewtonCodes.InvalidOption, $"the option {key} must be a whole number");
        }
        if (automatic)
        {
            foreach (var (key, value) in options)
                if (key == "threshold") threshold = (int)value;
            if (threshold < 1 || threshold > LimitedMemoryBfgs.DenseLimit)
                return Refuse(QuasiNewtonCodes.InvalidOption, $"the switch dimension must lie between 1 and {LimitedMemoryBfgs.DenseLimit}, the largest problem BFGS accepts");
            (name, _) = Select(start.Length, bounded, threshold);
        }
        var entry = Methods.FirstOrDefault(m => m.Name == name);
        if (entry is null)
            return Refuse(QuasiNewtonCodes.UnknownMethod, $"there is no method {name}; the methods are {string.Join(", ", Methods.Select(static m => m.Name))}");
        if (bounded && !entry.Bounded)
            return Refuse(QuasiNewtonCodes.InvalidOption, $"{name} is unconstrained, so it takes no bounds; use {LimitedMemoryBfgs.BoundedName}");
        foreach (var (key, _) in options)
        {
            if (key == "threshold")
            {
                if (!automatic) return Refuse(QuasiNewtonCodes.UnknownOption, $"the option threshold sets the switch dimension of the automatic choice, and {name} was named");
                continue;
            }
            if (!entry.Options.Contains(key))
                return Refuse(QuasiNewtonCodes.UnknownOption, $"{name} has no option {key}; its options are {string.Join(", ", entry.Options)}");
        }

        var built = Build(options, lower, upper, threshold);
        var result = name switch
        {
            LimitedMemoryBfgs.DenseName => LimitedMemoryBfgs.MinimizeDense(objective, start, built),
            LimitedMemoryBfgs.LimitedName => LimitedMemoryBfgs.Minimize(objective, start, built),
            _ => LimitedMemoryBfgs.MinimizeBounded(objective, start, built),
        };
        var selection = automatic ? Select(start.Length, bounded, threshold).Reason : "the method was named in the call";
        return new(result, name, automatic, threshold, selection);
    }

    private static QuasiNewtonOptions Build(IReadOnlyList<KeyValuePair<string, double>> options, double[]? lower, double[]? upper, int threshold)
    {
        var o = new QuasiNewtonOptions { Lower = lower, Upper = upper, SwitchDimension = threshold };
        foreach (var (key, value) in options)
        {
            var whole = (int)Math.Clamp(value, int.MinValue, int.MaxValue);
            o = key switch
            {
                "m" => o with { Memory = whole },
                "epsilon" => o with { CurvatureEpsilon = value },
                "c1" => o with { C1 = value },
                "c2" => o with { C2 = value },
                "gtol" => o with { GradientTolerance = value },
                "ftol" => o with { DecreaseTolerance = value },
                "xtol" => o with { StepTolerance = value },
                "window" => o with { DecreaseWindow = whole },
                "maxiter" => o with { MaximumIterations = whole },
                "maxeval" => o with { MaximumEvaluations = whole },
                "lsmaxeval" => o with { LineSearchEvaluations = whole },
                _ => o,
            };
        }
        return o;
    }
}
