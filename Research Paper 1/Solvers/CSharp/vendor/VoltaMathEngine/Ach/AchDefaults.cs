namespace VoltaMathEngine.Ach;

/// <summary>The capabilities the router may name today. Gated and unsupported entries exist so a request for them gets an honest blocker instead of a guess.</summary>
public static class AchDefaults
{
    public static AchCapabilityCatalog Capabilities() => new(
    [
        new("calculator", "Evaluate an expression", AchSupport.Executable, AchGuarantee.Exact, ["calculate", "evaluate", "simplify"], "calculator"),
        new("derivative", "Differentiate an expression", AchSupport.Executable, AchGuarantee.Exact, ["derivative", "differentiate", "diff", "slope"], "calculator"),
        new("integral", "Integrate an expression", AchSupport.Executable, AchGuarantee.Exact, ["integral", "integrate", "antiderivative", "area under"], "calculator", Condition: "closed form only"),
        new("limit", "Evaluate a limit", AchSupport.Executable, AchGuarantee.Exact, ["limit", "approaches", "tends"], "calculator"),
        new("graph2d", "Plot a 2D graph", AchSupport.Executable, AchGuarantee.Numeric, ["graph", "plot"], "graphing2d"),
        new("graph3d", "Plot a 3D surface", AchSupport.Executable, AchGuarantee.Numeric, ["surface", "3d"], "graphing3d"),
        new("statistics", "Statistics and regression", AchSupport.Executable, AchGuarantee.Numeric, ["regression", "mean", "median", "statistics", "correlation"], "statistics"),
        new("finance", "Finance calculators", AchSupport.Executable, AchGuarantee.Numeric, ["loan", "mortgage", "interest", "annuity"], "finance"),
        new("matrix", "Matrix operations", AchSupport.ProviderGated, AchGuarantee.Exact, ["matrix", "determinant", "eigenvalue", "inverse"], "calculator", ProviderGroup: "Linear Algebra & Tensors"),
        new("ode", "Differential equations", AchSupport.ProviderGated, AchGuarantee.Exact, ["differential equation", "ode"], "calculator", ProviderGroup: "Differential Equations"),
        new("proof", "Write a formal proof", AchSupport.Unsupported, AchGuarantee.Explanatory, ["proof", "prove"], "calculator", PlannedForMajorUpdate: false)
    ]);

    /// <summary>The ACH features and the evidence each one points at. The evidence names a test class that must exist and pass; the manifest validator checks the name.</summary>
    public static IReadOnlyList<AchFeature> Features() =>
    [
        new("ACH1.1", "Higher derivative steps grouped once per order", AchSupport.Executable, "AchCoreHardeningTests"),
        new("ACH1.2", "Derivative step compression, one to one", AchSupport.Executable, "AchCoreHardeningTests"),
        new("ACH1.3", "Complex constant base derivative rule", AchSupport.Executable, "AchCoreHardeningTests"),
        new("ACH1.4", "Imaginary base higher derivative corpus", AchSupport.Executable, "AchCoreHardeningTests"),
        new("ACH1.5", "Permanent core corpus", AchSupport.Executable, "AchCoreHardeningTests"),
        new("ACH2.1", "Intent object with empty policy slot", AchSupport.Executable, "AchRoutingTests"),
        new("ACH2.2", "Capability catalog with revision", AchSupport.Executable, "AchRoutingTests"),
        new("ACH2.3", "Feasibility preflight", AchSupport.Executable, "AchRoutingTests"),
        new("ACH2.4", "Deterministic first resolution", AchSupport.Executable, "AchRoutingTests"),
        new("ACH2.5", "Selection by guarantee", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.1", "Typed redirect action", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.2", "Model redirect disclosure", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.3", "Confidence floor and candidates", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.4", "Later group and not planned blockers", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.5", "Failure informed classification", AchSupport.Executable, "AchRoutingTests"),
        new("ACH3.6", "Opt in misroute log", AchSupport.Executable, "AchRoutingTests"),
        new("ACH4.1", "Grounded explanation input", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.2", "Annotation never alters steps", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.3", "AI marker persists", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.4", "Bracketed expression equivalence check", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.5", "Ungrounded number check", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.6", "Coverage aware gap notice", AchSupport.Executable, "AchExplanationTests"),
        new("ACH4.7", "Explain another way", AchSupport.Executable, "AchExplanationTests"),
        new("ACH5.1", "AI off by default with immediate cancel", AchSupport.Executable, "AchPrecautionTests"),
        new("ACH5.2", "Session disclaimer gate", AchSupport.Executable, "AchPrecautionTests"),
        new("ACH5.3", "Model provenance record", AchSupport.Executable, "AchPrecautionTests"),
        new("ACH5.4", "Local report store", AchSupport.Executable, "AchPrecautionTests"),
        new("ACH6.1", "Lazy load and idle unload", AchSupport.Executable, "AchRuntimeHostTests"),
        new("ACH6.2", "Context budget thresholds", AchSupport.Executable, "AchManifestTests"),
        new("ACH6.3", "Settings switch and session disclaimer wiring", AchSupport.Executable, "AchSessionTests"),
        new("ACH6.4", "Revision bound cancellable jobs", AchSupport.Executable, "AchRuntimeHostTests"),
        new("ACH6.5", "No model mode with one time status", AchSupport.Executable, "AchRuntimeHostTests"),
        new("ACH6.6", "Hardware tiers", AchSupport.Executable, "AchManifestTests"),
        new("ACH6.7", "Model catalog validation", AchSupport.Executable, "AchManifestTests")
    ];
}
