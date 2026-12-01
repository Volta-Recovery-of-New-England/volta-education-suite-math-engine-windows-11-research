using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Continuation;

/// <summary>
/// An algebraic function y(z) given by P(z, y) = 0 with rational coefficients, stored as the coefficient of each power of y, a polynomial in z.
/// </summary>
internal sealed class AlgebraicCurve
{
    internal AlgebraicCurve(IReadOnlyList<RPoly> coefficientsByPowerOfY)
    {
        var list = coefficientsByPowerOfY.ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        if (list.Count < 2) throw new ArgumentException("P must have degree 1 or more in y.");
        Coefficients = [.. list];
        Numeric = [.. Coefficients.Select(static p => p.Coefficients.Select(static r => ComplexPolynomials.ToDouble(r)).ToArray())];
    }

    /// <summary>Entry j is the coefficient of y^j as a polynomial in z.</summary>
    internal RPoly[] Coefficients { get; }

    private double[][] Numeric { get; }

    /// <summary>The degree n in y, which is the number of sheets.</summary>
    internal int Degree => Coefficients.Length - 1;

    /// <summary>The polynomial in y, with ascending coefficients, at the point z.</summary>
    internal Complex[] At(Complex z)
    {
        var result = new Complex[Coefficients.Length];
        for (var j = 0; j < result.Length; j++)
        {
            var sum = Complex.Zero;
            var c = Numeric[j];
            for (var i = c.Length - 1; i >= 0; i--) sum = sum * z + c[i];
            result[j] = sum;
        }
        return result;
    }

    internal static AlgebraicCurve? FromBivariate(Dictionary<(int X, int Y), Rational> terms)
    {
        if (terms.Count == 0) return null;
        var degree = terms.Keys.Max(static k => k.Y);
        if (degree < 1) return null;
        var parts = new RPoly[degree + 1];
        for (var j = 0; j <= degree; j++)
        {
            var row = terms.Where(t => t.Key.Y == j).ToList();
            var size = row.Count == 0 ? 0 : row.Max(static t => t.Key.X) + 1;
            var coefficients = Enumerable.Repeat(Rational.Zero, size).ToArray();
            foreach (var ((x, _), value) in row) coefficients[x] = value;
            parts[j] = new RPoly(coefficients);
        }
        return new AlgebraicCurve(parts);
    }

    /// <summary>The discriminant of P with respect to y, a polynomial in z, from the Sylvester determinant by fraction-free elimination.</summary>
    internal RPoly Discriminant()
    {
        var n = Degree;
        if (n == 1) return RPoly.One;
        var derivative = Enumerable.Range(1, n).Select(j => Coefficients[j].Scale(new Rational(j, 1))).ToArray();
        var size = 2 * n - 1;
        var matrix = new RPoly[size, size];
        for (var i = 0; i < size; i++)
            for (var j = 0; j < size; j++) matrix[i, j] = RPoly.Zero;
        // Rows 0..n-2 hold P (highest power first), shifted; rows n-1.. hold dP/dy.
        for (var i = 0; i < n - 1; i++)
            for (var j = 0; j <= n; j++) matrix[i, i + j] = Coefficients[n - j];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) matrix[n - 1 + i, i + j] = derivative[n - 1 - j];
        var resultant = Determinant(matrix, size);
        var sign = (n * (n - 1) / 2) % 2 == 0 ? 1 : -1;
        var (quotient, _) = resultant.DivRem(Coefficients[n]);
        return sign == 1 ? quotient : quotient.Neg();
    }

    private static RPoly Determinant(RPoly[,] m, int size)
    {
        var sign = 1;
        var previous = RPoly.One;
        for (var k = 0; k < size - 1; k++)
        {
            if (m[k, k].IsZero)
            {
                var swap = -1;
                for (var i = k + 1; i < size; i++) if (!m[i, k].IsZero) { swap = i; break; }
                if (swap < 0) return RPoly.Zero;
                for (var j = 0; j < size; j++) (m[k, j], m[swap, j]) = (m[swap, j], m[k, j]);
                sign = -sign;
            }
            for (var i = k + 1; i < size; i++)
                for (var j = k + 1; j < size; j++)
                {
                    var numerator = m[k, k].Mul(m[i, j]).Sub(m[i, k].Mul(m[k, j]));
                    var (q, rest) = numerator.DivRem(previous);
                    if (!rest.IsZero) throw new InvalidOperationException("Fraction-free elimination left a remainder.");
                    m[i, j] = q;
                }
            previous = m[k, k];
        }
        var det = m[size - 1, size - 1];
        return sign == 1 ? det : det.Neg();
    }
}

/// <summary>The monodromy of one branch point: the permutation of sheets around a small positive loop, with its cycle structure.</summary>
/// <param name="Position">The point; unused for infinity.</param>
/// <param name="IsInfinity">True for z = infinity, found from the loop around a large circle taken clockwise (the positive loop in w = 1/z).</param>
/// <param name="Permutation">Entry i is the sheet reached from sheet i; sheets are numbered from 0 in the order recorded at the base point.</param>
internal sealed record LocalMonodromy(Complex Position, bool IsInfinity, int[] Permutation)
{
    /// <summary>The cycle lengths, longest first, including fixed sheets as cycles of length 1.</summary>
    internal int[] CycleType => Cycles(Permutation).Select(static c => c.Length).OrderByDescending(static l => l).ToArray();

    /// <summary>The sum of (e - 1) over the points above this one, which is n minus the number of cycles.</summary>
    internal int Ramification => Permutation.Length - Cycles(Permutation).Count;

    internal static List<int[]> Cycles(int[] permutation)
    {
        var seen = new bool[permutation.Length];
        var cycles = new List<int[]>();
        for (var i = 0; i < permutation.Length; i++)
        {
            if (seen[i]) continue;
            var cycle = new List<int>();
            for (var j = i; !seen[j]; j = permutation[j]) { seen[j] = true; cycle.Add(j); }
            cycles.Add([.. cycle]);
        }
        return cycles;
    }
}

/// <summary>Everything the monodromy computation found for an algebraic function, or the code that stopped it.</summary>
/// <param name="Refusal">A code from <see cref="ContinuationCodes"/> when the computation did not finish; the other members may still describe what was found.</param>
/// <param name="Detail">A sentence on the refusal.</param>
/// <param name="Degree">The number of sheets.</param>
/// <param name="BasePoint">The regular point where all loops start.</param>
/// <param name="BaseRoots">The roots y at the base point in sheet order (real part, then imaginary part).</param>
/// <param name="Finite">The local monodromy at each finite branch point, in the order the loops are composed.</param>
/// <param name="Infinity">The local monodromy at infinity.</param>
/// <param name="Orbits">The groups of sheets the generated group moves among themselves; one group means the curve is irreducible.</param>
/// <param name="RelationHolds">Whether σ1 then σ2 then ... then σr then σ∞ is the identity.</param>
/// <param name="Genus">The genus of the compact Riemann surface, when the curve is irreducible and the data are consistent.</param>
internal sealed record AlgebraicMonodromy(
    string? Refusal,
    string? Detail,
    int Degree,
    Complex BasePoint,
    Complex[] BaseRoots,
    IReadOnlyList<LocalMonodromy> Finite,
    LocalMonodromy? Infinity,
    int[][] Orbits,
    bool RelationHolds,
    int? Genus,
    int Steps)
{
    /// <summary>The label of every permutation and of the genus: the roots were tracked in floating point, and no enclosure separates them.</summary>
    internal ApproximationStatus Status => Refusal is null ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;

    internal const string CompositionOrder = "Loops are composed in the order listed, first loop first: the sheet after σ1 then σ2 is σ2(σ1(s)). The product σ1, σ2, ..., σr, σ∞ is checked to be the identity.";
}

/// <summary>Root tracking for an algebraic function along paths, and the monodromy, irreducibility and genus that follow from it.</summary>
internal static class AlgebraicContinuation
{
    internal const int DefaultStepLimit = 400_000;

    /// <summary>The distance between two points of the Riemann sphere, so a root that is large is still comparable with the others.</summary>
    private static double Chordal(Complex a, Complex b) =>
        Complex.Abs(a - b) / Math.Sqrt((1 + a.Real * a.Real + a.Imaginary * a.Imaginary) * (1 + b.Real * b.Real + b.Imaginary * b.Imaginary));

    private static double MinSeparation(Complex[] roots, int index)
    {
        var best = double.PositiveInfinity;
        for (var j = 0; j < roots.Length; j++)
            if (j != index) best = Math.Min(best, Chordal(roots[index], roots[j]));
        return best;
    }

    /// <summary>The n roots at z in the recorded order: real part, then imaginary part, with ties judged to a relative tolerance.</summary>
    internal static Complex[] OrderedRoots(AlgebraicCurve curve, Complex z)
    {
        var roots = ComplexPolynomials.Roots(curve.At(z));
        var scale = Math.Max(1, roots.Length == 0 ? 1 : roots.Max(static r => Complex.Abs(r)));
        var tolerance = 1e-9 * scale;
        var sorted = roots.ToList();
        sorted.Sort((a, b) =>
        {
            if (Math.Abs(a.Real - b.Real) > tolerance) return a.Real.CompareTo(b.Real);
            return a.Imaginary.CompareTo(b.Imaginary);
        });
        return [.. sorted];
    }

    /// <summary>
    /// Carries the roots along the path. A step is kept only when every root moved by less than half its distance to the nearest other root, measured on the
    /// Riemann sphere at both ends, so each root stays in its own disc and the labels cannot cross. Otherwise the step is halved; a step that cannot be
    /// made small enough gives <see cref="ContinuationCodes.NearSingularity"/>.
    /// </summary>
    internal static (Complex[]? Roots, string? Refusal, int Steps) Track(AlgebraicCurve curve, Complex[] start, ContinuationPath path, int stepLimit = DefaultStepLimit)
    {
        var roots = (Complex[])start.Clone();
        var cursor = new PathCursor(path);
        var trial = Math.Max(path.Segments.Max(static s => s.Length) / 8, 1e-3);
        var steps = 0;
        var position = cursor.Position;
        while (!cursor.Done)
        {
            var next = cursor.Propose(trial);
            var coefficients = curve.At(next);
            var refined = ComplexPolynomials.Roots(coefficients, roots);
            var accepted = refined.Length == roots.Length && refined.All(static r => Complex.IsFinite(r));
            if (accepted)
            {
                for (var i = 0; i < roots.Length && accepted; i++)
                {
                    var move = Chordal(refined[i], roots[i]);
                    accepted = move < 0.5 * Math.Min(MinSeparation(roots, i), MinSeparation(refined, i)) && Residual(coefficients, refined[i]) < 1e-9;
                }
            }
            steps++;
            if (accepted)
            {
                roots = refined;
                position = next;
                cursor.Commit();
                trial *= 1.6;
                if (steps >= stepLimit) return (null, ContinuationCodes.StepLimit, steps);
                continue;
            }
            trial *= 0.5;
            if (trial < 1e-12 * Math.Max(1, Complex.Abs(position)) || steps >= stepLimit)
                return (null, steps >= stepLimit ? ContinuationCodes.StepLimit : ContinuationCodes.NearSingularity, steps);
        }
        return (roots, null, steps);
    }

    /// <summary>The size of the polynomial at the root relative to the size of its terms, so a root that is large or small is judged fairly.</summary>
    private static double Residual(Complex[] coefficients, Complex root)
    {
        var value = ComplexPolynomials.Horner(coefficients, root);
        var scale = 0.0;
        var power = 1.0;
        var magnitude = Complex.Abs(root);
        foreach (var c in coefficients)
        {
            scale += Complex.Abs(c) * power;
            power *= magnitude;
        }
        return scale == 0 ? 0 : Complex.Abs(value) / scale;
    }

    /// <summary>The sheet permutation of a closed path, read from where each tracked root ended. Null when an end root cannot be matched to exactly one start root.</summary>
    internal static int[]? PermutationOf(Complex[] start, Complex[] end)
    {
        var permutation = new int[start.Length];
        var used = new bool[start.Length];
        for (var i = 0; i < start.Length; i++)
        {
            var best = -1;
            var bestDistance = double.PositiveInfinity;
            for (var j = 0; j < start.Length; j++)
            {
                var d = Chordal(end[i], start[j]);
                if (d < bestDistance) { bestDistance = d; best = j; }
            }
            if (best < 0 || used[best] || bestDistance >= 0.5 * MinSeparation(start, best)) return null;
            used[best] = true;
            permutation[i] = best;
        }
        return permutation;
    }

    /// <summary>The roots of the discriminant and of the leading coefficient in y, each once. These are the candidate branch points, and infinity is examined separately.</summary>
    internal static Complex[] CandidatePoints(AlgebraicCurve curve, RPoly discriminant)
    {
        var product = discriminant.Mul(curve.Coefficients[^1]);
        if (product.Degree < 1) return [];
        var squareFree = product.DivRem(RPoly.Gcd(product, product.Derivative())).Quotient;
        return ComplexPolynomials.Roots(squareFree.Coefficients.Select(static r => new Complex(ComplexPolynomials.ToDouble(r), 0)).ToArray());
    }

    /// <summary>
    /// The monodromy group generators, irreducibility and genus. Loops share one base point outside a circle that holds every candidate branch point; each
    /// runs straight to a small circle around its point, turns once positively and returns. Infinity is the clockwise loop around that circle.
    /// </summary>
    internal static AlgebraicMonodromy Analyse(AlgebraicCurve curve, int stepLimit = DefaultStepLimit)
    {
        var n = curve.Degree;
        var empty = new AlgebraicMonodromy(null, null, n, Complex.Zero, [], [], null, [], false, null, 0);
        var content = curve.Coefficients.Aggregate(static (a, b) => RPoly.Gcd(a, b));
        if (content.Degree > 0)
            return empty with { Refusal = ContinuationCodes.Reducible, Detail = $"P has the factor of degree {content.Degree} in z alone, which does not involve y." };
        var discriminant = curve.Discriminant();
        if (discriminant.IsZero)
            return empty with { Refusal = ContinuationCodes.NotSquarefree, Detail = "The discriminant in y is identically zero, so P has a repeated factor." };
        var candidates = CandidatePoints(curve, discriminant);

        var centre = candidates.Length == 0 ? Complex.Zero : new Complex(candidates.Average(static c => c.Real), candidates.Average(static c => c.Imaginary));
        var spread = candidates.Length == 0 ? 0 : candidates.Max(c => Complex.Abs(c - centre));
        var radiusOfCircle = spread > 0 ? 3 * spread : 1.0;
        var minGap = double.PositiveInfinity;
        for (var i = 0; i < candidates.Length; i++)
            for (var j = i + 1; j < candidates.Length; j++) minGap = Math.Min(minGap, Complex.Abs(candidates[i] - candidates[j]));

        var basePoint = ChooseBase(candidates, centre, radiusOfCircle);
        var startRoots = OrderedRoots(curve, basePoint);
        if (MinSeparationAll(startRoots) <= 1e-9)
            return empty with { Refusal = ContinuationCodes.NearSingularity, Detail = "The base point is too close to a branch point.", BasePoint = basePoint, BaseRoots = startRoots };

        var loops = new List<LocalMonodromy>();
        var steps = 0;
        var direction = Complex.Abs(centre - basePoint) == 0 ? Complex.One : (centre - basePoint) / Complex.Abs(centre - basePoint);
        double Angle(Complex p) => Complex.Abs(p - basePoint) == 0 ? 0 : Math.Atan2(((p - basePoint) / direction).Imaginary, ((p - basePoint) / direction).Real);
        foreach (var point in candidates.OrderBy(Angle))
        {
            var distance = Complex.Abs(basePoint - point);
            var radius = 0.4 * Math.Min(distance, double.IsInfinity(minGap) ? distance : minGap);
            var (end, refusal, used) = Track(curve, startRoots, ContinuationPath.LoopAround(basePoint, point, radius), stepLimit);
            steps += used;
            if (end is null) return empty with { Refusal = refusal, Detail = $"The loop around {Format(point)} could not be tracked.", BasePoint = basePoint, BaseRoots = startRoots, Finite = loops, Steps = steps };
            var permutation = PermutationOf(startRoots, end);
            if (permutation is null) return empty with { Refusal = ContinuationCodes.NearSingularity, Detail = $"The roots after the loop around {Format(point)} could not be matched to the start.", BasePoint = basePoint, BaseRoots = startRoots, Finite = loops, Steps = steps };
            loops.Add(new LocalMonodromy(point, false, permutation));
        }

        var (clockwise, refusalInfinity, usedInfinity) = Track(curve, startRoots, ContinuationPath.Circle(centre, basePoint, counterclockwise: false), stepLimit);
        steps += usedInfinity;
        if (clockwise is null) return empty with { Refusal = refusalInfinity, Detail = "The loop around infinity could not be tracked.", BasePoint = basePoint, BaseRoots = startRoots, Finite = loops, Steps = steps };
        var atInfinity = PermutationOf(startRoots, clockwise);
        if (atInfinity is null) return empty with { Refusal = ContinuationCodes.NearSingularity, Detail = "The roots after the loop around infinity could not be matched to the start.", BasePoint = basePoint, BaseRoots = startRoots, Finite = loops, Steps = steps };
        var infinity = new LocalMonodromy(Complex.Zero, true, atInfinity);

        var relation = ProductIsIdentity(loops.Append(infinity).Select(static l => l.Permutation).ToList(), n);
        var orbits = OrbitsOf(loops.Append(infinity).Select(static l => l.Permutation).ToList(), n);
        var result = new AlgebraicMonodromy(null, null, n, basePoint, startRoots, loops, infinity, orbits, relation, null, steps);
        if (!relation)
            return result with { Refusal = ContinuationCodes.MonodromyRelation, Detail = "The loops in the recorded order do not multiply to the identity." };
        if (orbits.Length > 1)
            return result with
            {
                Refusal = ContinuationCodes.Reducible,
                Detail = $"The sheets split into {orbits.Length} groups of sizes {string.Join(", ", orbits.Select(static o => o.Length))}, one group for each factor of P in y over the complex numbers."
            };
        var total = loops.Sum(static l => l.Ramification) + infinity.Ramification;
        var twice = total - 2 * n + 2;
        if (twice < 0 || twice % 2 != 0)
            return result with { Refusal = ContinuationCodes.InconsistentBranching, Detail = $"The Riemann-Hurwitz count gives 2g - 2 = {twice - 2}, which is not the genus of a surface." };
        return result with { Genus = twice / 2 };
    }

    /// <summary>Whether applying the permutations in the listed order, first one first, returns every sheet to itself.</summary>
    internal static bool ProductIsIdentity(IReadOnlyList<int[]> permutations, int n)
    {
        var product = Enumerable.Range(0, n).ToArray();
        foreach (var permutation in permutations) product = product.Select(s => permutation[s]).ToArray();
        return product.SequenceEqual(Enumerable.Range(0, n));
    }

    private static string Format(Complex p) => $"{p.Real:G6} + {p.Imaginary:G6}i";

    private static double MinSeparationAll(Complex[] roots)
    {
        var best = double.PositiveInfinity;
        for (var i = 0; i < roots.Length; i++) best = Math.Min(best, MinSeparation(roots, i));
        return best;
    }

    /// <summary>
    /// A base point on a circle about the candidates, chosen so that no candidate is close to the straight run from the base point to another, which keeps
    /// the loops a standard set whose product is the loop around everything.
    /// </summary>
    private static Complex ChooseBase(Complex[] candidates, Complex centre, double radius)
    {
        var best = centre + radius;
        var bestScore = -1.0;
        for (var k = 0; k < 400; k++)
        {
            var angle = 2.399963229728653 * k + 0.7;
            var candidate = centre + Complex.FromPolarCoordinates(radius, angle);
            var score = double.PositiveInfinity;
            for (var i = 0; i < candidates.Length; i++)
            {
                for (var j = 0; j < candidates.Length; j++)
                {
                    if (i == j) continue;
                    score = Math.Min(score, DistanceToSegment(candidates[j], candidate, candidates[i]));
                }
            }
            if (candidates.Length < 2) score = 1;
            if (score > bestScore) { bestScore = score; best = candidate; }
        }
        return best;
    }

    private static double DistanceToSegment(Complex p, Complex a, Complex b)
    {
        var d = b - a;
        var t = Math.Clamp(((p - a) * Complex.Conjugate(d)).Real / (d.Real * d.Real + d.Imaginary * d.Imaginary), 0, 1);
        return Complex.Abs(p - (a + t * d));
    }

    private static int[][] OrbitsOf(IReadOnlyList<int[]> permutations, int n)
    {
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int x) { while (parent[x] != x) x = parent[x] = parent[parent[x]]; return x; }
        foreach (var permutation in permutations)
            for (var i = 0; i < n; i++) parent[Find(i)] = Find(permutation[i]);
        return [.. Enumerable.Range(0, n).GroupBy(Find).Select(static g => g.ToArray()).OrderBy(static g => g[0])];
    }
}
