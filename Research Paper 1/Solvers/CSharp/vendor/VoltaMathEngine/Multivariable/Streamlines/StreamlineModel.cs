using System.Collections.Immutable;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// The status strings of streamline results. A program matches on them, so they never change; a refusal's diagnostic starts with its status.
/// Every traced line is numerical: no streamline result is ever exact except seed positions and symbolically derived scalars.
/// </summary>
public static class StreamlineStatus
{
    public const string Exact = "exact";
    public const string Numerical = "numerical";
    public const string ResourceLimited = "resource-limited";
    public const string Unverified = "unverified";
    public const string NoGlobalStreamFunction = "unverified:no-global-stream-function";
    public const string UndefinedInvariant = "unverified:undefined-invariant";
    public const string UnsteadyField = "unsupported:unsteady-field";
    public const string Parameters = "unsupported:parameters";
    public const string Dimension = "unsupported:dimension";
    public const string Form = "unsupported:form";
    public const string Seed = "unsupported:seed";
    public const string ParseError = "parse-error";
    public const string MissingField = "unsupported:missing-field";

    /// <summary>Strongest first. A collection of results is no stronger than its weakest member.</summary>
    private static readonly string[] Order = [Exact, Numerical, ResourceLimited, Unverified];

    /// <summary>The weaker of two statuses; any refusal (an unsupported status) is weaker than every result.</summary>
    public static string Weakest(string a, string b)
    {
        static int Rank(string s) { var i = Array.IndexOf(Order, s); return i < 0 ? Order.Length : i; }
        return Rank(a) >= Rank(b) ? a : b;
    }

    public static bool IsRefusal(string status) => status.StartsWith("unsupported:", StringComparison.Ordinal) || status == ParseError;
}

/// <summary>Why a traced line ended. Each end of a line carries exactly one.</summary>
public static class StopReasons
{
    /// <summary>The speed fell below the stated threshold; an equilibrium may only be approached as time grows, so this does not claim arrival.</summary>
    public const string Equilibrium = "equilibrium";
    public const string Boundary = "boundary";
    /// <summary>The line came back through the section at the seed within the return tolerance after the minimum travel.</summary>
    public const string ClosedOrbit = "closed-orbit";
    /// <summary>The pseudo-time or arclength budget of the seed was used up.</summary>
    public const string Budget = "budget";
    public const string StepBudget = "step-budget";
    /// <summary>The integrator could not keep its tolerance without going below its smallest step.</summary>
    public const string StepTooSmall = "step-too-small";
    /// <summary>The field stopped being finite and real along the line.</summary>
    public const string FieldUndefined = "field-undefined";
    /// <summary>Even-spacing placement stopped the line where it came closer than the test distance to another line.</summary>
    public const string Spacing = "spacing";

    /// <summary>The priority used when two stops fall at the same point: equilibrium, boundary, closed orbit, budget, step budget.</summary>
    internal static int Priority(string reason) => reason switch
    {
        Equilibrium => 0,
        Boundary => 1,
        ClosedOrbit => 2,
        Budget => 3,
        StepBudget => 4,
        _ => 5,
    };
}

public enum SeedDirection { Forward, Backward, Both }

/// <summary>Pseudo-time follows x' = v(x); arclength follows dx/ds = v/|v|, which is undefined where v = 0, so the speed stop is always on.</summary>
public enum LineParametrization { PseudoTime, Arclength }

/// <summary>A starting point with the direction to follow, the parametrization, and the pseudo-time or arclength budget of each direction.</summary>
public sealed record StreamSeed(ImmutableArray<double> Point, SeedDirection Direction = SeedDirection.Forward, LineParametrization Parametrization = LineParametrization.PseudoTime, double Budget = 10)
{
    public int Dimension => Point.Length;
}

/// <summary>An axis-aligned box in field coordinates. Points on a face are inside.</summary>
public sealed record FieldBox(ImmutableArray<double> Lower, ImmutableArray<double> Upper)
{
    public int Dimension => Lower.Length;

    public static FieldBox Of(params double[] bounds)
    {
        if (bounds.Length % 2 != 0 || bounds.Length < 4) throw new ArgumentException("A box takes a lower and an upper bound for each coordinate.");
        var lower = new double[bounds.Length / 2];
        var upper = new double[bounds.Length / 2];
        for (var i = 0; i < lower.Length; i++) { lower[i] = bounds[2 * i]; upper[i] = bounds[2 * i + 1]; }
        return new([.. lower], [.. upper]);
    }

    public bool IsValid => Lower.Length == Upper.Length && Lower.Length > 0 && Enumerable.Range(0, Lower.Length).All(i => double.IsFinite(Lower[i]) && double.IsFinite(Upper[i]) && Lower[i] < Upper[i]);

    public bool Contains(IReadOnlyList<double> point)
    {
        for (var i = 0; i < Lower.Length; i++) if (!(point[i] >= Lower[i] && point[i] <= Upper[i])) return false;
        return true;
    }

    /// <summary>Within a relative 1e-12 of the box size of some face.</summary>
    public bool OnBoundary(IReadOnlyList<double> point)
    {
        for (var i = 0; i < Lower.Length; i++)
        {
            var slack = 1e-12 * Math.Max(1, Upper[i] - Lower[i]);
            if (Math.Abs(point[i] - Lower[i]) <= slack || Math.Abs(point[i] - Upper[i]) <= slack) return true;
        }
        return false;
    }

    public double Diagonal => Math.Sqrt(Enumerable.Range(0, Lower.Length).Sum(i => (Upper[i] - Lower[i]) * (Upper[i] - Lower[i])));
}

/// <summary>
/// The stop rules attached to a tracer. A null return tolerance or minimum travel is resolved from the integrator tolerance and the seed's size,
/// and the resolved values are what the line reports.
/// </summary>
public sealed record StopRules(double SpeedThreshold = 1e-6, double? ReturnTolerance = null, double? MinimumTravel = null, int MaximumSteps = 20_000, FieldBox? Domain = null)
{
    public static StopRules Default { get; } = new();

    /// <summary>The integrator tolerance of every tracer unless one is given: relative 1e-6, absolute 1e-9, in field coordinates.</summary>
    public static NumericalTolerance DefaultTolerance { get; } = new(1e-9, 1e-6);

    internal StopRules Resolve(NumericalTolerance tolerance, IReadOnlyList<double> seed)
    {
        var scale = Math.Max(1, seed.Max(Math.Abs));
        var returnTolerance = ReturnTolerance ?? 100 * (tolerance.Absolute + tolerance.Relative * scale);
        return this with { ReturnTolerance = returnTolerance, MinimumTravel = MinimumTravel ?? 10 * returnTolerance };
    }
}

/// <summary>
/// A traced field line: the accepted integrator points in field coordinates, the parameter at each (pseudo-time, or signed arclength, negative on the
/// backward half), the travelled arclength at each (signed the same way), and why each end stopped. Between points <see cref="TryEvaluate"/> integrates
/// afresh from the stored point before the parameter, at the line's tolerance. The status says how the line ended; the verification stays unverified until
/// an invariant check has passed on it.
/// </summary>
public sealed record FieldLine(
    ImmutableArray<double[]> Points,
    ImmutableArray<double> Parameters,
    ImmutableArray<double> Arclengths,
    string StopReason,
    string? BackwardStopReason,
    string Status,
    LineParametrization Parametrization,
    NumericalTolerance Tolerance,
    StopRules Rules,
    int Steps,
    int Evaluations,
    string? Diagnostic)
{
    /// <summary>The integrator state [x…, s] at a local parameter of each half, re-integrated from the nearest stored point at or before it.</summary>
    internal Func<double, double[]?>? Forward { get; init; }
    internal Func<double, double[]?>? Backward { get; init; }
    internal double ForwardEnd { get; init; }
    internal double BackwardEnd { get; init; }

    public int Dimension => Points.Length == 0 ? 0 : Points[0].Length;

    /// <summary>The total arclength of the line.</summary>
    public double Length => Arclengths.Length == 0 ? 0 : Arclengths[^1] - Arclengths[0];

    /// <summary>
    /// Unverified unless an invariant check passed on this line, in which case it is numerical: a pass is consistent with the line and does not
    /// certify it. Only <see cref="FieldLineChecks"/> raises it, on the copy of the line it returns in <see cref="InvariantCheck.Line"/>.
    /// </summary>
    public string Verification { get; internal init; } = StreamlineStatus.Unverified;

    /// <summary>The invariant whose passed check raised <see cref="Verification"/>, or null.</summary>
    public string? VerifiedBy { get; internal init; }

    /// <summary>
    /// The point at a parameter, integrated at the line's tolerance from the stored point just before it (the cubic interpolant between steps is
    /// far less accurate than the steps themselves); refused outside the traced part.
    /// </summary>
    public bool TryEvaluate(double parameter, out double[] point)
    {
        point = [];
        if (Points.Length == 0 || parameter < Parameters[0] || parameter > Parameters[^1]) return false;
        var (solution, local, end) = parameter >= 0 ? (Forward, parameter, ForwardEnd) : (Backward, -parameter, BackwardEnd);
        if (solution is null)
        {
            // A supplied line has no integrator behind it: linear interpolation between stored points.
            var index = 0;
            while (index + 2 < Parameters.Length && Parameters[index + 1] < parameter) index++;
            if (Parameters.Length == 1) { point = (double[])Points[0].Clone(); return true; }
            var span = Parameters[index + 1] - Parameters[index];
            var w = span == 0 ? 0 : (parameter - Parameters[index]) / span;
            point = [.. Points[index].Select((v, i) => v + w * (Points[index + 1][i] - v))];
            return true;
        }
        if (local > end || solution(local) is not { } state) return false;
        point = state[..^1];
        return true;
    }

    /// <summary>A line made from supplied points, for checking a line traced elsewhere (a baseline method, another tool). It has no integrator behind it.</summary>
    public static FieldLine FromPoints(IReadOnlyList<double[]> points, IReadOnlyList<double> parameters, NumericalTolerance tolerance, string stopReason = StopReasons.Budget)
    {
        if (points.Count == 0 || points.Count != parameters.Count) throw new ArgumentException("A supplied line needs one parameter for each point.");
        var lengths = new double[points.Count];
        for (var i = 1; i < points.Count; i++) lengths[i] = lengths[i - 1] + Distance(points[i - 1], points[i]);
        return new([.. points.Select(static p => (double[])p.Clone())], [.. parameters], [.. lengths], stopReason, null, StreamlineStatus.Numerical, LineParametrization.PseudoTime, tolerance, StopRules.Default, points.Count - 1, 0, "Supplied points; no integrator stands behind them.");
    }

    internal static double Distance(double[] a, double[] b)
    {
        var sum = 0.0;
        for (var i = 0; i < a.Length; i++) sum += (a[i] - b[i]) * (a[i] - b[i]);
        return Math.Sqrt(sum);
    }
}
