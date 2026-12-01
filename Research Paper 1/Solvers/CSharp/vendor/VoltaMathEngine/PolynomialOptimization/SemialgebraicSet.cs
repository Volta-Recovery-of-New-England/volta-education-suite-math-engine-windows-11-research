using System.Collections.Immutable;

using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The exact verdict of a membership test, with the value of every generator at the point.</summary>
public sealed record MembershipResult(string Status, ImmutableArray<Rational> InequalityValues, ImmutableArray<Rational> EquationValues);

/// <summary>The float verdict of a membership test: inside, outside or undecided within the tolerance, never boundary.</summary>
public sealed record FloatMembershipResult(string Status, ImmutableArray<double> InequalityValues, ImmutableArray<double> EquationValues);

/// <summary>
/// A basic closed semialgebraic set K = {x ∈ ℝⁿ : gⱼ(x) ≥ 0, hₖ(x) = 0} with rational generators, kept in canonical generator form. Emptiness,
/// compactness and a nonempty interior are not decided here; they stay unknown unless a certificate is supplied elsewhere.
/// </summary>
public sealed class SemialgebraicSet
{
    /// <summary>The largest Gram basis any later step may build, C(n + t, n) monomials.</summary>
    public const int GramSizeCap = 5000;

    private SemialgebraicSet(ImmutableArray<string> names, ImmutableArray<ExactPolynomial> inequalities, ImmutableArray<ExactPolynomial> equations,
        Rational? negativeConstant, ImmutableArray<string> warnings)
    {
        Names = names;
        Inequalities = inequalities;
        Equations = equations;
        NegativeConstant = negativeConstant;
        Warnings = warnings;
    }

    public ImmutableArray<string> Names { get; }
    public int Variables => Names.Length;
    public ImmutableArray<ExactPolynomial> Inequalities { get; }
    public ImmutableArray<ExactPolynomial> Equations { get; }

    /// <summary>A nonzero negative constant inequality was given, so the set is empty (an exact, trivial certificate).</summary>
    public bool EmptyByConstant => NegativeConstant is not null;

    /// <summary>
    /// A negative constant c that lies in the quadratic module: the constant inequality c ≥ 0 itself, or −|e| for a false constant equation e = 0 (whose
    /// pair ±e are both generators). Then −1 = (1/|c|)·c ∈ M, and p = ((p + 1)/2)² + (1/|c|)·c·((p − 1)/2)² puts every p in M.
    /// </summary>
    public Rational? NegativeConstant { get; }

    /// <summary>The exact identity target = ((target + 1)/2)² + (1/|c|)·c·((target − 1)/2)² for a set that is empty by a constant, or null.</summary>
    public ModuleIdentity? EmptyIdentity(ExactPolynomial target)
    {
        if (NegativeConstant is not { } c) return null;
        var n = Variables;
        var one = ExactPolynomial.Constant(n, Rational.One);
        var half = Rational.One / new Rational(2, 1);
        var plus = target.Add(one).Scale(half);
        var minus = target.Subtract(one).Scale(half);
        var terms = ImmutableArray.Create(new WeightedSquare(Rational.One, one, plus), new WeightedSquare(Rational.One / -c, ExactPolynomial.Constant(n, c), minus));
        var identity = new ModuleIdentity(target, terms, "a negative constant generator");
        return identity.Holds ? identity : null;
    }

    /// <summary>The note that leads every answer on a set that is empty by a constant.</summary>
    public string EmptyNote => $"{PolynomialOptimizationCodes.EmptyByConstant}: the generator {NegativeConstant} ≥ 0 is a negative constant, so K is empty; −1 = (1/{-NegativeConstant})·({NegativeConstant}) is an exact certificate";

    public ImmutableArray<string> Warnings { get; }

    /// <summary>
    /// Builds the set: each generator is put in canonical form (denominators cleared, integer content removed), duplicates and positive constants
    /// are dropped, the zero polynomial is dropped with a warning, and a negative constant inequality marks the set empty.
    /// </summary>
    public static SemialgebraicSet Create(IReadOnlyList<string> names, IEnumerable<ExactPolynomial> inequalities, IEnumerable<ExactPolynomial> equations)
    {
        var warnings = new List<string>();
        var g = new List<ExactPolynomial>();
        Rational? negative = null;
        foreach (var p in inequalities)
        {
            if (p.IsZero) { warnings.Add("an inequality 0 ≥ 0 holds everywhere and was dropped"); continue; }
            if (p.Degree == 0)
            {
                if (p.ConstantTerm < Rational.Zero) { negative ??= p.ConstantTerm; warnings.Add($"{PolynomialOptimizationCodes.EmptyByConstant}: the inequality {p.ConstantTerm} ≥ 0 is false, so the set is empty"); }
                continue;
            }
            var c = p.Canonical();
            if (!g.Any(q => q.Equals(c))) g.Add(c);
        }
        var h = new List<ExactPolynomial>();
        foreach (var p in equations)
        {
            if (p.IsZero) { warnings.Add("an equation 0 = 0 holds everywhere and was dropped"); continue; }
            if (p.Degree == 0)
            {
                var e = p.ConstantTerm;
                negative ??= e < Rational.Zero ? e : -e;
                warnings.Add($"{PolynomialOptimizationCodes.EmptyByConstant}: the equation {e} = 0 is false, so the set is empty");
                continue;
            }
            var c = p.Canonical();
            if (!h.Any(q => q.Equals(c) || q.Equals(c.Negate()))) h.Add(c);
        }
        return new([.. names], [.. g], [.. h], negative, [.. warnings]);
    }

    /// <summary>The degree of each inequality, dⱼ = ⌈deg gⱼ / 2⌉, and d_K = max dⱼ (0 with no inequalities).</summary>
    public (ImmutableArray<int> Degrees, ImmutableArray<int> HalfDegrees, int DK) DegreeProfile()
    {
        var degrees = Inequalities.Select(static g => g.Degree).ToImmutableArray();
        var half = degrees.Select(static d => (d + 1) / 2).ToImmutableArray();
        return (degrees, half, half.IsEmpty ? 0 : half.Max());
    }

    /// <summary>The generators of the quadratic module: the inequalities and, on request, the pair ±h for each equation.</summary>
    public ImmutableArray<ExactPolynomial> ModuleGenerators(bool splitEquations)
        => splitEquations ? [.. Inequalities, .. Equations.SelectMany(static h => new[] { h, h.Negate() })] : Inequalities;

    /// <summary>The Gram basis size C(n + t, n) at order t, refused above <see cref="GramSizeCap"/>.</summary>
    public long GramSize(int order)
    {
        var size = Monomial.CountUpTo(Variables, order);
        if (size > GramSizeCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.SizeCap, $"the Gram basis at order {order} has {size} monomials; the cap is {GramSizeCap}");
        return size;
    }

    /// <summary>Exact membership: inside when every gⱼ &gt; 0 and every hₖ = 0, boundary when some gⱼ = 0, outside otherwise.</summary>
    public MembershipResult Member(IReadOnlyList<Rational> point)
    {
        if (point.Count != Variables) throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the point needs {Variables} coordinates");
        var gv = Inequalities.Select(g => g.Evaluate(point)).ToImmutableArray();
        var hv = Equations.Select(h => h.Evaluate(point)).ToImmutableArray();
        var status = EmptyByConstant || gv.Any(static v => v < Rational.Zero) || hv.Any(static v => v != Rational.Zero)
            ? PolynomialOptimizationCodes.Outside
            : gv.Any(static v => v == Rational.Zero) ? PolynomialOptimizationCodes.Boundary : PolynomialOptimizationCodes.Inside;
        return new(status, gv, hv);
    }

    /// <summary>Float membership: a generator within <paramref name="tolerance"/> of zero makes the verdict undecided; boundary is never returned.</summary>
    public FloatMembershipResult MemberFloat(IReadOnlyList<double> point, double tolerance = 1e-9)
    {
        if (point.Count != Variables) throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the point needs {Variables} coordinates");
        var gv = Inequalities.Select(g => g.Evaluate(point)).ToImmutableArray();
        var hv = Equations.Select(h => h.Evaluate(point)).ToImmutableArray();
        string status;
        if (EmptyByConstant || gv.Any(v => v < -tolerance) || hv.Any(v => Math.Abs(v) > tolerance)) status = PolynomialOptimizationCodes.Outside;
        else if (gv.Any(v => Math.Abs(v) <= tolerance) || hv.Length > 0) status = PolynomialOptimizationCodes.UndecidedFloat;
        else status = PolynomialOptimizationCodes.Inside;
        return new(status, gv, hv);
    }
}
