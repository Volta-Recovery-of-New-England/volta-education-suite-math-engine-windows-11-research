using System.Diagnostics;
using System.Globalization;

namespace VoltaMathEngine.Groebner;

/// <summary>
/// The caps a Gröbner computation runs under: S-pairs processed, basis elements, total degree of any basis element or S-pair lcm, and wall time.
/// The defaults are the interactive ones; only the caller raises them.
/// </summary>
public sealed record GroebnerLimits(int Pairs, int Size, int Degree, double Seconds)
{
    public static GroebnerLimits Default { get; } = new(10_000, 2_000, 60, 30);

    /// <summary>The largest values a caller may set, so a typed cap cannot overflow a counter or wait for days.</summary>
    public static GroebnerLimits Ceiling { get; } = new(1_000_000, 100_000, 1_000, 3_600);

    public string Text => string.Create(CultureInfo.InvariantCulture, $"{Pairs} pairs, {Size} basis elements, degree {Degree}, {Seconds} s");
}

/// <summary>
/// The running resource record of one call. Caps are checked before each pair, when an element is added and inside every reduction step; a breach
/// throws, so the whole call fails and no partial basis or half-reduced polynomial is returned.
/// </summary>
public sealed class GroebnerBudget(GroebnerLimits limits)
{
    private readonly Stopwatch _clock = Stopwatch.StartNew();

    public GroebnerLimits Limits { get; } = limits;
    public int PairsProcessed { get; private set; }
    public int PairsSkipped { get; private set; }
    public int LargestBasis { get; private set; }
    public int LargestDegree { get; private set; }
    public long ReductionSteps { get; private set; }
    public double Seconds => _clock.Elapsed.TotalSeconds;

    /// <summary>The degree of each basis element at the moment it was added, in order: the growth record of the run.</summary>
    public List<int> Growth { get; } = [];

    public void BeforePair(int lcmDegree)
    {
        if (PairsProcessed >= Limits.Pairs)
            throw Breach(GroebnerCodes.LimitedPairs, $"the cap of {Limits.Pairs} S-pairs was reached");
        if (lcmDegree > Limits.Degree)
            throw Breach(GroebnerCodes.LimitedDegree, $"an S-pair of degree {lcmDegree} exceeds the degree cap of {Limits.Degree}");
        Time();
        PairsProcessed++;
    }

    public void Skipped() => PairsSkipped++;

    public void Added(int size, int degree)
    {
        LargestBasis = Math.Max(LargestBasis, size);
        LargestDegree = Math.Max(LargestDegree, degree);
        Growth.Add(degree);
        if (size > Limits.Size)
            throw Breach(GroebnerCodes.LimitedSize, $"the basis grew to {size} elements, above the cap of {Limits.Size}");
        if (degree > Limits.Degree)
            throw Breach(GroebnerCodes.LimitedDegree, $"a basis element of degree {degree} exceeds the degree cap of {Limits.Degree}");
    }

    public void Step()
    {
        ReductionSteps++;
        if ((ReductionSteps & 63) == 0) Time();
    }

    public void Time()
    {
        if (_clock.Elapsed.TotalSeconds > Limits.Seconds)
            throw Breach(GroebnerCodes.LimitedTime, $"the wall-time cap of {Limits.Seconds.ToString(CultureInfo.InvariantCulture)} s was reached");
    }

    private GroebnerRefusal Breach(string code, string what)
        => new(code, $"{what}; no basis is returned, and this is not a verdict about the system ({Record})");

    /// <summary>The caps in force and the resources used, attached to every answer.</summary>
    public string Record => string.Create(CultureInfo.InvariantCulture,
        $"resources: caps {Limits.Text}; used {PairsProcessed} pairs ({PairsSkipped} skipped by a criterion), largest basis {LargestBasis}, largest degree {LargestDegree}, {ReductionSteps} reduction steps, {Seconds:0.000} s");
}
