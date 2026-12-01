namespace VoltaMathEngine.Installation;

public enum SetupStep { Welcome, Hardware, OptionalAi, Model, Complete }
public enum SetupStepState { Pending, Active, Succeeded, Skipped, Failed }
public sealed record SetupWizardSnapshot(SetupStep Step, IReadOnlyDictionary<SetupStep, SetupStepState> States, string? FailureReason, bool CanUseCore);

public sealed class SetupWizard
{
    private readonly Dictionary<SetupStep, SetupStepState> _states = Enum.GetValues<SetupStep>().ToDictionary(step => step, step => SetupStepState.Pending);
    public SetupStep CurrentStep { get; private set; } = SetupStep.Welcome;
    public string? FailureReason { get; private set; }
    public bool CanUseCore => _states[SetupStep.Hardware] == SetupStepState.Succeeded && (_states[SetupStep.OptionalAi] is SetupStepState.Succeeded or SetupStepState.Skipped);

    public SetupWizard() => _states[CurrentStep] = SetupStepState.Active;
    public SetupWizardSnapshot Snapshot() => new(CurrentStep, new Dictionary<SetupStep, SetupStepState>(_states), FailureReason, CanUseCore);
    public void CompleteCurrent()
    {
        if (_states[CurrentStep] != SetupStepState.Active) throw new InvalidOperationException("The current setup step is not active.");
        _states[CurrentStep] = SetupStepState.Succeeded;
        if (CurrentStep == SetupStep.Complete) return;
        CurrentStep = CurrentStep switch { SetupStep.Welcome => SetupStep.Hardware, SetupStep.Hardware => SetupStep.OptionalAi, SetupStep.OptionalAi => SetupStep.Model, SetupStep.Model => SetupStep.Complete, _ => SetupStep.Complete };
        _states[CurrentStep] = SetupStepState.Active;
    }
    public void SkipOptionalAi()
    {
        if (CurrentStep != SetupStep.OptionalAi || _states[CurrentStep] != SetupStepState.Active) throw new InvalidOperationException("Optional AI is not the active setup step.");
        _states[CurrentStep] = SetupStepState.Skipped;
        CurrentStep = SetupStep.Model; _states[CurrentStep] = SetupStepState.Active;
    }
    public void Fail(string reason)
    {
        if (string.IsNullOrWhiteSpace(reason)) throw new ArgumentException("A setup failure requires a reason.", nameof(reason));
        _states[CurrentStep] = SetupStepState.Failed; FailureReason = reason;
    }
    public void Retry()
    {
        if (_states[CurrentStep] != SetupStepState.Failed) throw new InvalidOperationException("The current setup step has not failed.");
        _states[CurrentStep] = SetupStepState.Active; FailureReason = null;
    }
}
