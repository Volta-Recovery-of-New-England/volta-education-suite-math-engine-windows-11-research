using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Continuation;

/// <summary>Codes for results of continuation and monodromy work that are not a value. Each starts with its machine code.</summary>
internal static class ContinuationCodes
{
    /// <summary>The polynomial is not irreducible over the complex numbers; the sheet groups are returned.</summary>
    public const string Reducible = "reducible";
    /// <summary>The product of the local permutations in the recorded order is not the identity, which points to a tracking error.</summary>
    public const string MonodromyRelation = "failed:monodromy-relation";
    /// <summary>The Riemann-Hurwitz count gave a genus that is not a whole number or is negative.</summary>
    public const string InconsistentBranching = "failed:inconsistent-branching";
    /// <summary>A path passed too close to a branch or singular point for the step control to separate the roots or stay inside the convergence disc.</summary>
    public const string NearSingularity = "inconclusive:path-near-singularity";
    /// <summary>The step count passed the limit.</summary>
    public const string StepLimit = "resource-limited:step-limit";
    /// <summary>The request is malformed: a constant polynomial, a polynomial that is not in the stated variables, or a path with no length.</summary>
    public const string Invalid = "unsupported:invalid-argument";
    /// <summary>The polynomial has a repeated factor in y, so its discriminant is zero and the sheets are not distinct.</summary>
    public const string NotSquarefree = "reducible:repeated-factor";
}

/// <summary>Complex polynomial helpers shared by the continuation code: evaluation and simultaneous root finding.</summary>
internal static class ComplexPolynomials
{
    internal static double ToDouble(Rational r) => r.ToDouble();

    internal static Complex Horner(IReadOnlyList<Complex> ascending, Complex z)
    {
        var sum = Complex.Zero;
        for (var i = ascending.Count - 1; i >= 0; i--) sum = sum * z + ascending[i];
        return sum;
    }

    internal static Complex Derivative(IReadOnlyList<Complex> ascending, Complex z)
    {
        var sum = Complex.Zero;
        for (var i = ascending.Count - 1; i >= 1; i--) sum = sum * z + ascending[i] * i;
        return sum;
    }

    /// <summary>
    /// Every root of the polynomial by the Aberth-Ehrlich iteration, started from <paramref name="guess"/> when it has the right length and from a ring
    /// around the Cauchy bound otherwise. Roots are refined by Newton steps at the end. A leading coefficient that is exactly zero is dropped.
    /// </summary>
    internal static Complex[] Roots(IReadOnlyList<Complex> ascending, IReadOnlyList<Complex>? guess = null, int maxIterations = 300)
    {
        var count = ascending.Count;
        while (count > 0 && ascending[count - 1] == Complex.Zero) count--;
        var degree = count - 1;
        if (degree < 1) return [];
        var c = ascending.Take(count).ToArray();
        // Roots at the origin split off exactly, so the iteration never has to approach a multiple root there. With a guess the order of the
        // roots must stay that of the guess, so nothing is split off.
        var zeros = 0;
        while (guess is null && zeros < degree && c[zeros] == Complex.Zero) zeros++;
        if (zeros > 0)
        {
            var rest = Roots(c.Skip(zeros).ToArray());
            return [.. Enumerable.Repeat(Complex.Zero, zeros), .. rest];
        }
        if (degree == 1) return [-c[0] / c[1]];
        if (guess is not null && guess.Count != degree) guess = null;
        var z = new Complex[degree];
        if (guess is { Count: var g } && g == degree) for (var i = 0; i < degree; i++) z[i] = guess[i];
        else
        {
            var bound = 1 + c.Take(degree).Max(v => Complex.Abs(v / c[degree]));
            var lower = Complex.Abs(c[0] / c[degree]);
            var radius = Math.Max(Math.Min(bound, Math.Pow(Math.Max(lower, 1e-300), 1.0 / degree) * 1.5 + 0.1), 1e-3);
            for (var i = 0; i < degree; i++) z[i] = Complex.FromPolarCoordinates(radius, 2 * Math.PI * i / degree + 0.4);
        }
        for (var iteration = 0; iteration < maxIterations; iteration++)
        {
            var worst = 0.0;
            for (var i = 0; i < degree; i++)
            {
                var p = Horner(c, z[i]);
                if (p == Complex.Zero) continue;
                var dp = Derivative(c, z[i]);
                if (dp == Complex.Zero) { z[i] += 1e-8 * (1 + Complex.Abs(z[i])); continue; }
                var ratio = p / dp;
                var sum = Complex.Zero;
                for (var j = 0; j < degree; j++)
                    if (j != i && z[i] != z[j]) sum += 1 / (z[i] - z[j]);
                var correction = ratio / (1 - ratio * sum);
                z[i] -= correction;
                worst = Math.Max(worst, Complex.Abs(correction) / Math.Max(Complex.Abs(z[i]), 1e-300));
            }
            if (worst < 1e-15) break;
        }
        for (var i = 0; i < degree; i++)
            for (var k = 0; k < 3; k++)
            {
                var dp = Derivative(c, z[i]);
                if (dp == Complex.Zero) break;
                var step = Horner(c, z[i]) / dp;
                if (!Complex.IsFinite(step) || Complex.Abs(step) > 1e-6 * Math.Max(1, Complex.Abs(z[i]))) break;
                z[i] -= step;
            }
        return z;
    }
}
