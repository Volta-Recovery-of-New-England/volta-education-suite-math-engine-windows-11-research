namespace VoltaMathEngine.NumericalMethods;

/// <summary>What a numerical minimization call reports. A minimum can mean where it happens or how low it goes, so the choice is a setting.</summary>
public enum MinimumReport
{
    /// <summary>The argument at which the function is lowest.</summary>
    Location,
    /// <summary>The lowest value of the function.</summary>
    Value,
    /// <summary>A vector holding the location and then the value.</summary>
    Both
}

/// <summary>
/// The accuracy and interpretation choices behind the calculator's numerical operations. The defaults ask for the closest agreement double
/// precision allows; loosening them trades accuracy for speed on hard inputs.
/// </summary>
public sealed record NumericalSettings(
    NumericalTolerance Tolerance,
    NumericalBudget Budget,
    MinimumReport MinimumReport = MinimumReport.Location,
    bool PolishMinimumLocation = true)
{
    public static NumericalSettings Default { get; } = new(NumericalTolerance.Tight, NumericalBudget.Standard);

    private static NumericalSettings _active = Default;

    /// <summary>The settings the calculator operations read on each call.</summary>
    public static NumericalSettings Active
    {
        get => Volatile.Read(ref _active);
        set
        {
            ArgumentNullException.ThrowIfNull(value);
            if (!value.Tolerance.IsValid) throw new ArgumentException("The tolerance must be finite, non-negative and not zero.", nameof(value));
            if (!value.Budget.IsValid) throw new ArgumentException("The budget limits must be positive.", nameof(value));
            Volatile.Write(ref _active, value);
        }
    }
}
