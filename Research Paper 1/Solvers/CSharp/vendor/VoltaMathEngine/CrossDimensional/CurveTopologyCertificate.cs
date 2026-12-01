using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using SideKey = (VoltaMathEngine.Numerics.Rational X0, VoltaMathEngine.Numerics.Rational Y0, VoltaMathEngine.Numerics.Rational X1, VoltaMathEngine.Numerics.Rational Y1);

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// The certified topology of a plane algebraic curve in a closed rectangle. The square-free part of f is split into the user's coprime factors, and
/// factors whose real curves meet in the window are analysed together. Each group is certified by Plantinga–Vegter subdivision in exact rational
/// interval arithmetic, extended in two ways: crossings with the window edge are isolated exactly and become arc ends, and each real singular point
/// is enclosed in a small dyadic block in which the curve is proven to be a cone over its exactly counted crossings of the block's boundary.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    private const int MaximumSubdivisionDepth = 30;
    private const int MaximumLeaves = 20_000;
    private const int MaximumBlockLevel = 24;
    private const int MaximumTiles = 1024;

    /// <summary>Raised inside the certified path when the curve has a feature that the method cannot decide; the reason becomes a note.</summary>
    private sealed class CurveUnresolved(string message) : Exception(message);

    private sealed record Square(Rational X0, Rational Y0, Rational Size, int Depth)
    {
        public Rational X1 => X0 + Size;
        public Rational Y1 => Y0 + Size;
    }

    /// <summary>
    /// A segment of the vertical line x = <see cref="Value"/> or the horizontal line y = <see cref="Value"/>, from <see cref="Lo"/> to <see cref="Hi"/>
    /// in the other coordinate, with the exact simple crossings of the curve on the closed segment. <see cref="Block"/> is the singular block whose
    /// boundary it belongs to, or −1 for the window edge.
    /// </summary>
    private sealed record ExactEdge(bool Vertical, Rational Value, Rational Lo, Rational Hi, IReadOnlyList<ExactPoint> Roots, int Block)
    {
        public bool Holds(Square s, int side) => side switch
        {
            0 => !Vertical && Value == s.Y0 && Lo <= s.X0 && s.X1 <= Hi,
            1 => Vertical && Value == s.X1 && Lo <= s.Y0 && s.Y1 <= Hi,
            2 => !Vertical && Value == s.Y1 && Lo <= s.X0 && s.X1 <= Hi,
            _ => Vertical && Value == s.X0 && Lo <= s.Y0 && s.Y1 <= Hi,
        };

        /// <summary>True when the segment from p to q (both on the line) lies on this edge.</summary>
        public bool Holds((Rational X, Rational Y) p, (Rational X, Rational Y) q)
        {
            if (Vertical) return p.X == Value && q.X == Value && Lo <= Min(p.Y, q.Y) && Max(p.Y, q.Y) <= Hi;
            return p.Y == Value && q.Y == Value && Lo <= Min(p.X, q.X) && Max(p.X, q.X) <= Hi;
        }

        /// <summary>The indices of the crossings in the closed interval [a, b] of the free coordinate.</summary>
        public List<int> RootsIn(Rational a, Rational b)
        {
            if (b < a) (a, b) = (b, a);
            var lo = ExactPoint.Of(a); var hi = ExactPoint.Of(b);
            var found = new List<int>();
            for (var i = 0; i < Roots.Count; i++)
                if (Roots[i].CompareTo(lo) >= 0 && Roots[i].CompareTo(hi) <= 0) found.Add(i);
            return found;
        }

        public (double X, double Y) Position(int i) => Vertical ? (Value.ToDouble(), Roots[i].Approximate()) : (Roots[i].Approximate(), Value.ToDouble());
    }

    /// <summary>A real singular point (A, B) with the dyadic block around it, the block's four edges, and the number of branches leaving the point.</summary>
    private sealed record SingularBlock(Rational A, Rational B, Square Box, Rational Cell, int Level, IReadOnlyList<ExactEdge> Edges)
    {
        public int Branches => Edges.Sum(static e => e.Roots.Count);
    }

    /// <summary>One certified group: the components, the counts that make up the answer, the singular blocks and the leaf count.</summary>
    private sealed record CertifiedGroup(List<CurveTopologyComponent> Components, int FirstBetti, int EdgeCrossings, List<SingularBlock> Blocks, int Leaves);

    /// <summary>The certified topology of the whole curve, with the polynomial of each group for the independent trace.</summary>
    private sealed record CertifiedCurve(List<CurveTopologyComponent> Components, int FirstBetti, int EdgeCrossings, List<CurveSingularPoint> Singular, int Leaves, List<SparsePolynomial> Groups, List<string> Notes);

    private static Rational Min(Rational a, Rational b) => a < b ? a : b;

    private static Rational Max(Rational a, Rational b) => a > b ? a : b;

    private static Rational Two => new(2, 1);

    private static Rational PowerOfTwo(int k) => new(BigInteger.Pow(2, k), 1);

    private static SparsePolynomial ShiftBy(SparsePolynomial p, string v, Rational by)
        => by == Rational.Zero ? p : p.Compose(v, PlanarAlgebra.Variable(v).Add(PlanarAlgebra.Constant(by)));

    private static ExactPolynomial ToExact(SparsePolynomial p, string[] names) => ExactPolynomial.FromExpression(p.ToExpression(), names);

    private static string Q(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString(System.Globalization.CultureInfo.InvariantCulture) : $"{r.Numerator}/{r.Denominator}";

    /// <summary>Interval enclosures of polynomials on squares: direct interval evaluation intersected with the mean-value form.</summary>
    private sealed class Encloser(string[] names)
    {
        private readonly Dictionary<ExactPolynomial, (ExpressionNode P, ExpressionNode Px, ExpressionNode Py)> _cache = new(ReferenceEqualityComparer.Instance);

        public CertifiedEnclosure? Of(ExactPolynomial p, Rational x0, Rational y0, Rational size)
        {
            if (!_cache.TryGetValue(p, out var e)) _cache[p] = e = (p.ToExpression(names), p.Derivative(0).ToExpression(names), p.Derivative(1).ToExpression(names));
            var box = new RationalBox(new Dictionary<string, CertifiedEnclosure> { [names[0]] = new(x0, x0 + size), [names[1]] = new(y0, y0 + size) });
            var direct = BoxEnclosure.Of(e.P, box);
            if (BoxEnclosure.Of(e.Px, box) is not { } px || BoxEnclosure.Of(e.Py, box) is not { } py) return direct;
            // The mean-value form p(c) + ∇p(B)·(B − c) shrinks quadratically with the box, which matters for expanded products whose terms cancel.
            var half = size / Two;
            var offset = new CertifiedEnclosure(-half, half);
            var centre = CertifiedEnclosure.Exact(p.Evaluate([x0 + half, y0 + half]));
            var meanValue = centre.Add(px.Multiply(offset)).Add(py.Multiply(offset));
            if (direct is null) return meanValue;
            var lo = Max(direct.Lower, meanValue.Lower);
            var hi = Min(direct.Upper, meanValue.Upper);
            return lo <= hi ? new(lo, hi) : direct;
        }

        public static bool ExcludesZero(CertifiedEnclosure? e) => e is not null && (e.Lower > Rational.Zero || e.Upper < Rational.Zero);
    }

    // ---- the whole curve -----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Certifies the topology of f = 0 in [x0, x1] × [y0, y1], or raises <see cref="CurveUnresolved"/> (or an exact-tool refusal) naming what could
    /// not be decided. Factors whose real curves share no point of the closed window are certified one at a time and their counts added, since the
    /// curve is then their disjoint union; factors that meet are certified together, where their meeting points are singular points.
    /// </summary>
    private static CertifiedCurve CertifyCurve(ExpressionNode expression, string[] names, Rational x0, Rational x1, Rational y0, Rational y1)
    {
        string x = names[0], y = names[1];
        if (!SparsePolynomial.TryFromExpression(expression, out var whole) || !PlanarAlgebra.OnlyIn(whole, x, y) || PlanarAlgebra.IsConstant(whole))
            throw new CurveUnresolved("the subdivision needs a non-constant polynomial in the two variables with rational coefficients");
        PlanarAlgebra.CheckDegree(whole);
        var factors = PlanarAlgebra.CoprimePieces(expression, whole, x, y).Select(static p => p.Poly).ToList();
        var notes = new List<string>();
        if (factors.Count == 0) throw new CurveUnresolved("the polynomial has no non-constant factor");
        var parent = Enumerable.Range(0, factors.Count).ToArray();
        int Find(int i) => parent[i] == i ? i : parent[i] = Find(parent[i]);
        for (var i = 0; i < factors.Count; i++)
            for (var j = i + 1; j < factors.Count; j++)
            {
                if (Find(i) == Find(j)) continue;
                var meet = ExactPlanarSolver.Solve(factors[i], factors[j], x, y);
                if (meet is null || meet.Value.Real.Any(p => Place(p, x, y, x0, x1, y0, y1) >= 0)) parent[Find(j)] = Find(i);
            }
        var groups = Enumerable.Range(0, factors.Count).GroupBy(Find)
            .Select(g => g.Aggregate(PlanarAlgebra.Constant(Rational.One), (p, k) => p.Multiply(factors[k]))).ToList();
        if (groups.Count > 1)
            notes.Add($"The square-free part of f splits into {groups.Count} groups of factors whose real curves share no point of the closed window (checked by exact solving), so each group is certified on its own and the counts are added.");
        var components = new List<CurveTopologyComponent>();
        var singular = new List<CurveSingularPoint>();
        int betti = 0, crossings = 0, leaves = 0;
        foreach (var group in groups)
        {
            var result = CertifyGroup(group, names, x0, x1, y0, y1);
            components.AddRange(result.Components);
            betti += result.FirstBetti;
            crossings += result.EdgeCrossings;
            leaves += result.Leaves;
            foreach (var block in result.Blocks)
            {
                singular.Add(new(Ex.Rat(block.A), Ex.Rat(block.B), block.A.ToDouble(), block.B.ToDouble(), block.Branches));
                notes.Add($"At the singular point ({Q(block.A)}, {Q(block.B)}): in the block [{Q(block.Box.X0)}, {Q(block.Box.X1)}] × [{Q(block.Box.Y0)}, {Q(block.Box.Y1)}] the squared distance to the point has no critical point on the curve other than the point itself (exact solving), and every one of the {block.Branches} exact crossings of the block's boundary is transversal and leads inward, so the curve there is {(block.Branches == 0 ? "the point alone (an isolated real point)" : $"{block.Branches} arcs meeting at the point")}.");
            }
        }
        return new(components, betti, crossings, singular, leaves, groups, notes);
    }

    /// <summary>
    /// Where an exact solution lies relative to the closed rectangle, by exact signs of x − x0, x − x1, y − y0, y − y1 at the point: −1 outside, 1 in the
    /// open interior, 0 on the boundary.
    /// </summary>
    private static int Place(PlanarPoint p, string x, string y, Rational x0, Rational x1, Rational y0, Rational y1)
    {
        var u = PlanarAlgebra.Variable(x); var v = PlanarAlgebra.Variable(y);
        var sx0 = p.SignOf(u.Subtract(PlanarAlgebra.Constant(x0)), x, y);
        var sx1 = p.SignOf(u.Subtract(PlanarAlgebra.Constant(x1)), x, y);
        var sy0 = p.SignOf(v.Subtract(PlanarAlgebra.Constant(y0)), x, y);
        var sy1 = p.SignOf(v.Subtract(PlanarAlgebra.Constant(y1)), x, y);
        if (sx0 < 0 || sx1 > 0 || sy0 < 0 || sy1 > 0) return -1;
        return sx0 > 0 && sx1 < 0 && sy0 > 0 && sy1 < 0 ? 1 : 0;
    }

    /// <summary>
    /// The exact crossings of g = 0 with a closed axis-parallel segment. Returns the reason instead when the segment lies on the curve, a crossing is
    /// at an end of the segment, or a crossing has multiplicity above one (the curve is tangent to the segment there or singular on it).
    /// </summary>
    private static (ExactEdge? Edge, string? Problem) EdgeOf(SparsePolynomial g, string x, string y, bool vertical, Rational value, Rational lo, Rational hi, int block)
    {
        var line = vertical ? $"{x} = {Q(value)}" : $"{y} = {Q(value)}";
        var free = vertical ? y : x;
        var restricted = PlanarAlgebra.Univariate(PlanarAlgebra.Substitute(g, vertical ? x : y, value), free);
        if (restricted.IsZero) return (null, $"the curve contains the segment of the line {line} from {free} = {Q(lo)} to {Q(hi)}");
        var roots = new List<ExactPoint>();
        foreach (var (root, multiplicity) in PlanarAlgebra.RealRoots(restricted))
        {
            int below = root.CompareTo(ExactPoint.Of(lo)), above = root.CompareTo(ExactPoint.Of(hi));
            if (below < 0 || above > 0) continue;
            if (below == 0 || above == 0)
                return (null, $"the curve passes through the corner ({(vertical ? Q(value) : Q(below == 0 ? lo : hi))}, {(vertical ? Q(below == 0 ? lo : hi) : Q(value))})");
            if (multiplicity > 1)
                return (null, $"the curve meets the line {line} at {free} ≈ {G(root.Approximate())} with multiplicity {multiplicity}, so it is tangent to the line there (or singular on it) and does not cross it transversally");
            roots.Add(root);
        }
        return (new(vertical, value, lo, hi, roots, block), null);
    }

    // ---- one group ------------------------------------------------------------------------------------------------------------------------------------

    private static CertifiedGroup CertifyGroup(SparsePolynomial g, string[] names, Rational x0, Rational x1, Rational y0, Rational y1)
    {
        string x = names[0], y = names[1];
        // The window edges: bottom, right, top, left.
        var edges = new List<ExactEdge>();
        foreach (var (vertical, value, lo, hi) in new[] { (false, y0, x0, x1), (true, x1, y0, y1), (false, y1, x0, x1), (true, x0, y0, y1) })
        {
            var (edge, problem) = EdgeOf(g, x, y, vertical, value, lo, hi, -1);
            if (problem is not null) throw new CurveUnresolved($"{CrossDimensionalCodes.Unresolved}: on the window edge, {problem}; the window cannot be cut there transversally, so the arcs are not certified");
            edges.Add(edge!);
        }
        var windowCrossings = edges.Sum(static e => e.Roots.Count);

        // The window is tiled by equal squares on one dyadic grid, so every subdivision square and every singular block align.
        Rational width = x1 - x0, height = y1 - y0;
        var denominator = width.Denominator / BigInteger.GreatestCommonDivisor(width.Denominator, height.Denominator) * height.Denominator;
        var wn = width.Numerator * (denominator / width.Denominator);
        var hn = height.Numerator * (denominator / height.Denominator);
        var common = BigInteger.GreatestCommonDivisor(wn, hn);
        BigInteger nx = wn / common, ny = hn / common;
        if (nx * ny > MaximumTiles)
            throw new CurveUnresolved($"the window's sides are in the ratio {nx} : {ny}, which needs more than {MaximumTiles} equal squares to tile it exactly");
        var tile = new Rational(common, denominator);

        // Singular points: exact solutions of g = g_x = g_y = 0.
        var gx = g.Derivative(x); var gy = g.Derivative(y);
        var solved = ExactPlanarSolver.Solve([g, gx, gy], x, y)
            ?? throw new CurveUnresolved("the square-free part still shares a curve with its derivatives, which cannot happen for a square-free polynomial; nothing is claimed");
        var blocks = new List<SingularBlock>();
        var levels = new List<int>();
        var points = new List<(Rational A, Rational B)>();
        foreach (var point in solved.Real)
        {
            var place = Place(point, x, y, x0, x1, y0, y1);
            if (place < 0) continue;
            if (place == 0) throw new CurveUnresolved($"{CrossDimensionalCodes.Unresolved}: the curve has a singular point on the window edge near ({G(point.X)}, {G(point.Y)}), so the window does not cut it cleanly");
            if (point.RationalCoordinate(0) is not { } a || point.RationalCoordinate(1) is not { } b)
                throw new CurveUnresolved($"{CrossDimensionalCodes.Unresolved}: the singular point near ({G(point.X)}, {G(point.Y)}) has irrational coordinates, and the local cone test needs the point exactly");
            points.Add((a, b));
        }
        var analysers = points.Select(p => new BlockAnalyser(g, names, p.A, p.B)).ToList();
        foreach (var analyser in analysers) blocks.Add(analyser.Find(x0, y0, tile, x0, x1, y0, y1, 1, blocks.Count));
        // Blocks must be disjoint (closed sets); shrink overlapping ones.
        for (var guard = 0; guard < 4 * MaximumBlockLevel; guard++)
        {
            var clash = -1;
            for (var i = 0; i < blocks.Count && clash < 0; i++)
                for (var j = i + 1; j < blocks.Count; j++)
                    if (Meet(blocks[i].Box, blocks[j].Box)) { clash = blocks[i].Level <= blocks[j].Level ? i : j; break; }
            if (clash < 0) break;
            blocks[clash] = analysers[clash].Find(x0, y0, tile, x0, x1, y0, y1, blocks[clash].Level + 1, clash);
        }
        for (var i = 0; i < blocks.Count; i++)
            for (var j = i + 1; j < blocks.Count; j++)
                if (Meet(blocks[i].Box, blocks[j].Box))
                    throw new CurveUnresolved($"{CrossDimensionalCodes.Unresolved}: the blocks around the singular points ({Q(blocks[i].A)}, {Q(blocks[i].B)}) and ({Q(blocks[j].A)}, {Q(blocks[j].B)}) could not be made disjoint");
        foreach (var block in blocks) edges.AddRange(block.Edges);

        var F = ToExact(g, names);
        var Fx = F.Derivative(0); var Fy = F.Derivative(1);
        var enclose = new Encloser(names);
        bool Dropped(Square s) => Encloser.ExcludesZero(enclose.Of(F, s.X0, s.Y0, s.Size));
        bool C1(Square s)
        {
            if (enclose.Of(Fx, s.X0, s.Y0, s.Size) is not { } ex || enclose.Of(Fy, s.X0, s.Y0, s.Size) is not { } ey) return false;
            var dot = ex.Multiply(ex).Add(ey.Multiply(ey));
            return dot.Lower > Rational.Zero || dot.Upper < Rational.Zero;
        }
        IEnumerable<Square> Children(Square s)
        {
            var h = s.Size / Two;
            foreach (var (dx, dy) in new[] { (0, 0), (1, 0), (0, 1), (1, 1) })
                yield return new(s.X0 + h * new Rational(dx, 1), s.Y0 + h * new Rational(dy, 1), h, s.Depth + 1);
        }

        // Subdivision. Squares inside a singular block are skipped (the block is resolved); larger squares that overlap a block, or touch it along an
        // edge while larger than one of its cells, are split, so every leaf beside a block has its whole side on the block's boundary.
        var leaves = new List<Square>();
        var queue = new Queue<Square>();
        for (var i = 0; i < (int)nx; i++)
            for (var j = 0; j < (int)ny; j++)
                queue.Enqueue(new(x0 + tile * new Rational(i, 1), y0 + tile * new Rational(j, 1), tile, 0));
        while (queue.Count > 0)
        {
            var s = queue.Dequeue();
            if (blocks.Any(b => Inside(s, b.Box))) continue;
            if (Dropped(s)) continue;
            var split = blocks.Any(b => Overlap(s, b.Box) || (s.Size > b.Cell && Adjacent(s, b.Box)));
            if (!split && s.Depth > 0 && C1(s)) { leaves.Add(s); continue; }
            if (s.Depth >= MaximumSubdivisionDepth || leaves.Count + queue.Count > MaximumLeaves)
                throw new CurveUnresolved($"a box of side {G(s.Size.ToDouble())} near ({G(s.X0.ToDouble())}, {G(s.Y0.ToDouble())}) passes neither the exclusion test nor the gradient test within the subdivision limits ({MaximumSubdivisionDepth} levels, {MaximumLeaves} boxes)");
            foreach (var child in Children(s)) queue.Enqueue(child);
        }

        // Balance the leaves (neighbours differ in size by at most a factor 2), and split any leaf whose side on the window edge or on a block holds
        // more than one exact crossing, until both hold. Children of a gradient-test box pass the gradient test; those excluded by f are dropped.
        while (true)
        {
            var big = leaves.Where(l => leaves.Any(o => o.Size * Two < l.Size && Adjacent(l, o))).ToList();
            var crowded = leaves.Where(l => Enumerable.Range(0, 4).Any(side => edges.Any(e => e.Holds(l, side) && SideRoots(e, l, side) > 1))).ToList();
            var split = big.Union(crowded).ToList();
            if (split.Count == 0) break;
            foreach (var leaf in split)
            {
                leaves.Remove(leaf);
                if (leaf.Depth >= MaximumSubdivisionDepth) throw new CurveUnresolved($"two exact crossings of an edge near ({G(leaf.X0.ToDouble())}, {G(leaf.Y0.ToDouble())}) could not be separated within {MaximumSubdivisionDepth} levels");
                leaves.AddRange(Children(leaf).Where(c => !Dropped(c)));
            }
            if (leaves.Count > MaximumLeaves) throw new CurveUnresolved($"balancing the subdivision needed more than {MaximumLeaves} boxes");
        }

        // Sign changes on each leaf's boundary (its corners and the corners of smaller neighbours on its sides). A sign change on the window edge or
        // a block's boundary is matched to the unique exact crossing on that closed side. A point where f is exactly 0 counts as positive: that is the
        // sign pattern of f + δ for every small enough δ > 0, the excluded boxes stay excluded and the gradient test is unchanged, so this is a valid
        // subdivision of f + δ = 0. On the leaves ∇f ≠ 0, and every crossing of the window edge and of a block boundary is simple and away from the
        // corners, so f + δ = 0 and f = 0 are isotopic there for small δ; a crossing at a shared corner is matched once, on the side whose ends differ.
        int Sign(Rational px, Rational py) => F.Evaluate([px, py]).Numerator.Sign >= 0 ? 1 : -1;
        var segments = new List<(SideKey A, SideKey B)>();
        var external = new Dictionary<SideKey, (int Edge, int Root)>();
        var matched = new HashSet<(int, int)>();
        foreach (var leaf in leaves)
        {
            var boundary = Boundary(leaf, leaves);
            var changes = new List<SideKey>();
            for (var i = 0; i < boundary.Count; i++)
            {
                var p = boundary[i]; var q = boundary[(i + 1) % boundary.Count];
                if (Sign(p.X, p.Y) == Sign(q.X, q.Y)) continue;
                var key = Key(p, q);
                changes.Add(key);
                var e = edges.FindIndex(candidate => candidate.Holds(p, q));
                if (e < 0) continue;
                var roots = edges[e].Vertical ? edges[e].RootsIn(p.Y, q.Y) : edges[e].RootsIn(p.X, q.X);
                if (roots.Count != 1)
                    throw new CurveUnresolved($"a side of a box at ({G(leaf.X0.ToDouble())}, {G(leaf.Y0.ToDouble())}) changes sign but holds {roots.Count} exact crossings, so the sign changes and the crossings disagree; nothing is claimed");
                if (!matched.Add((e, roots[0]))) throw new CurveUnresolved("an exact edge crossing was matched to two sign changes; nothing is claimed");
                external[key] = (e, roots[0]);
            }
            if (changes.Count == 0) continue;
            if (changes.Count != 2)
                throw new CurveUnresolved($"a box of side {G(leaf.Size.ToDouble())} near ({G(leaf.X0.ToDouble())}, {G(leaf.Y0.ToDouble())}) has {changes.Count} sign changes on its boundary, which this construction does not join");
            segments.Add((changes[0], changes[1]));
        }
        var expected = edges.Sum(static e => e.Roots.Count);
        if (matched.Count != expected)
            throw new CurveUnresolved($"{matched.Count} sign changes on the window edge and block boundaries were found for {expected} exact crossings; nothing is claimed");

        // The graph: a node for each crossing of a box side and one for each singular point; an edge for each leaf's arc and for each branch from a
        // block's boundary crossing to its singular point.
        var nodes = new Dictionary<SideKey, int>();
        var position = new List<(double X, double Y)>();
        var windowEnd = new List<bool>();
        var links = new List<(int A, int B)>();
        var incidence = new Dictionary<SideKey, int>();
        var centre = new List<int>();
        foreach (var block in blocks)
        {
            centre.Add(position.Count);
            position.Add((block.A.ToDouble(), block.B.ToDouble()));
            windowEnd.Add(false);
        }
        int Node(SideKey k)
        {
            if (nodes.TryGetValue(k, out var id)) return id;
            id = position.Count;
            nodes[k] = id;
            if (external.TryGetValue(k, out var at))
            {
                position.Add(edges[at.Edge].Position(at.Root));
                windowEnd.Add(edges[at.Edge].Block < 0);
                if (edges[at.Edge].Block >= 0) links.Add((id, centre[edges[at.Edge].Block]));
            }
            else
            {
                position.Add(Locate(F, k));
                windowEnd.Add(false);
            }
            return id;
        }
        foreach (var (a, b) in segments)
        {
            incidence[a] = incidence.GetValueOrDefault(a) + 1;
            incidence[b] = incidence.GetValueOrDefault(b) + 1;
            links.Add((Node(a), Node(b)));
        }
        foreach (var (k, count) in incidence)
            if (count != (external.ContainsKey(k) ? 1 : 2))
                throw new CurveUnresolved("a crossing point on a box side is not shared by the right number of boxes, so the pieces do not close up");

        var (components, betti) = Assemble(position, windowEnd, links);
        return new(components, betti, windowCrossings, blocks, leaves.Count);
    }

    /// <summary>The number of exact crossings on one side of a leaf that lies on the given edge.</summary>
    private static int SideRoots(ExactEdge e, Square l, int side)
        => side is 0 or 2 ? e.RootsIn(l.X0, l.X1).Count : e.RootsIn(l.Y0, l.Y1).Count;

    private static bool Inside(Square s, Square b) => s.X0 >= b.X0 && s.X1 <= b.X1 && s.Y0 >= b.Y0 && s.Y1 <= b.Y1;

    private static bool Overlap(Square s, Square b) => s.X0 < b.X1 && b.X0 < s.X1 && s.Y0 < b.Y1 && b.Y0 < s.Y1;

    private static bool Meet(Square s, Square b) => s.X0 <= b.X1 && b.X0 <= s.X1 && s.Y0 <= b.Y1 && b.Y0 <= s.Y1;

    /// <summary>The crossing on an interior box side, placed by bisection in floating point (the position is drawn, not certified; the topology is).</summary>
    private static (double X, double Y) Locate(ExactPolynomial f, SideKey k)
    {
        double ax = k.X0.ToDouble(), ay = k.Y0.ToDouble(), bx = k.X1.ToDouble(), by = k.Y1.ToDouble();
        double Value(double t) => f.Evaluate([ax + (bx - ax) * t, ay + (by - ay) * t]);
        double lo = 0, hi = 1; var positive = Value(0) >= 0;
        for (var i = 0; i < 60; i++) { var m = (lo + hi) / 2; if (Value(m) >= 0 == positive) lo = m; else hi = m; }
        var t = (lo + hi) / 2;
        return (ax + (bx - ax) * t, ay + (by - ay) * t);
    }

    /// <summary>
    /// Components of the curve graph with b₁ = E − V + C. A component is open when it holds an arc end on the window edge. Each component is drawn as
    /// edge-disjoint trails, starting from its odd-degree nodes, so a node or a figure-eight is drawn without repeating an arc.
    /// </summary>
    private static (List<CurveTopologyComponent> Components, int FirstBetti) Assemble(List<(double X, double Y)> position, List<bool> windowEnd, List<(int A, int B)> links)
    {
        var count = position.Count;
        var parent = Enumerable.Range(0, count).ToArray();
        int Find(int i) => parent[i] == i ? i : parent[i] = Find(parent[i]);
        var incident = Enumerable.Range(0, count).Select(static _ => new List<int>()).ToArray();
        for (var e = 0; e < links.Count; e++)
        {
            parent[Find(links[e].A)] = Find(links[e].B);
            incident[links[e].A].Add(e);
            incident[links[e].B].Add(e);
        }
        var used = new bool[links.Count];
        var components = new List<CurveTopologyComponent>();
        foreach (var group in Enumerable.Range(0, count).GroupBy(Find))
        {
            var members = group.ToList();
            var paths = new List<IReadOnlyList<Graph3DPoint>>();
            Graph3DPoint At(int n) => new(position[n].X, position[n].Y, 0);
            foreach (var first in members.OrderBy(n => incident[n].Count % 2 == 1 ? 0 : 1))
            {
                while (incident[first].Any(k => !used[k]))
                {
                    var path = new List<Graph3DPoint> { At(first) };
                    var at = first;
                    while (incident[at].FirstOrDefault(k => !used[k], -1) is var e and >= 0)
                    {
                        used[e] = true;
                        at = links[e].A == at ? links[e].B : links[e].A;
                        path.Add(At(at));
                    }
                    paths.Add(path);
                }
            }
            if (paths.Count == 0) paths.Add([At(members[0])]);
            components.Add(new(!members.Any(n => windowEnd[n]), paths));
        }
        return (components, links.Count - count + components.Count);
    }

    // ---- singular blocks ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The local analysis at a rational singular point p = (a, b). In coordinates u = x − a, v = y − b, let C = f_u·v − f_v·u, which vanishes exactly
    /// where the curve is tangent to a circle about p. The common factor gcd(f, C) consists of circles about p (and the point p, from the factor
    /// u² + v²); after it is divided out as f = gcd·f₁, the real solutions of f₁ = C₁ = 0 other than p are the points where the squared distance to p
    /// has a critical point on the curve. A block B is accepted when it lies inside the window, excludes every such solution, the remaining circle
    /// factor has an interval enclosure on B that excludes 0, and every exact crossing of ∂B is simple and points inward along the direction in which
    /// the distance to p decreases. Then each arc entering B runs monotonically to p and none leaves again, so the curve in B is the cone on its
    /// boundary crossings, and the number of crossings is the number of branches at p.
    /// </summary>
    private sealed class BlockAnalyser
    {
        private readonly SparsePolynomial _g;
        private readonly string _x, _y;
        private readonly Rational _a, _b;
        private readonly SparsePolynomial _c, _fu, _fv;
        private readonly ExactPolynomial? _circles;
        private readonly List<PlanarPoint> _others;
        private readonly Encloser _enclose;

        public BlockAnalyser(SparsePolynomial g, string[] names, Rational a, Rational b)
        {
            _g = g; _x = names[0]; _y = names[1]; _a = a; _b = b;
            _enclose = new Encloser(names);
            var f = ShiftBy(ShiftBy(g, _x, a), _y, b);
            var u = PlanarAlgebra.Variable(_x); var v = PlanarAlgebra.Variable(_y);
            _fu = f.Derivative(_x); _fv = f.Derivative(_y);
            _c = _fu.Multiply(v).Subtract(_fv.Multiply(u));
            var radius = u.Multiply(u).Add(v.Multiply(v));
            var common = _c.IsZero ? f : PlanarAlgebra.Gcd(f, _c, _x, _y);
            var f1 = PlanarAlgebra.IsConstant(common) ? f : PlanarAlgebra.ExactDivide(f, common, _x, _y);
            var rest = common;
            for (var guard = 0; guard < 64 && !PlanarAlgebra.IsConstant(rest) && !PlanarAlgebra.IsConstant(PlanarAlgebra.Gcd(rest, radius, _x, _y)); guard++)
                rest = PlanarAlgebra.ExactDivide(rest, radius, _x, _y);
            _circles = PlanarAlgebra.IsConstant(rest) ? null : ToExact(rest, names);
            _others = [];
            if (PlanarAlgebra.IsConstant(f1)) return;
            var c1 = f1.Derivative(_x).Multiply(v).Subtract(f1.Derivative(_y).Multiply(u));
            if (c1.IsZero) throw new CurveUnresolved($"at the singular point ({Q(a)}, {Q(b)}) the curve is a union of circles about the point that was not separated; nothing is claimed");
            var solved = ExactPlanarSolver.Solve([f1, c1], _x, _y)
                ?? throw new CurveUnresolved($"at the singular point ({Q(a)}, {Q(b)}) the curve and the circles about it share a component; nothing is claimed");
            foreach (var point in solved.Real)
                if (point.SignOf(u, _x, _y) != 0 || point.SignOf(v, _x, _y) != 0) _others.Add(point);
        }

        /// <summary>The block at the first level from <paramref name="level"/> that passes every test, or <see cref="CurveUnresolved"/>.</summary>
        public SingularBlock Find(Rational gridX, Rational gridY, Rational tile, Rational x0, Rational x1, Rational y0, Rational y1, int level, int index)
        {
            string? last = null;
            for (var l = level; l <= MaximumBlockLevel; l++)
            {
                var h = tile / PowerOfTwo(l);
                // The block is the 2 × 2 group of grid cells around the grid vertex nearest p, so p lies in its interior.
                var cx = gridX + h * new Rational(Floor((_a - gridX) / h + new Rational(1, 2)), 1);
                var cy = gridY + h * new Rational(Floor((_b - gridY) / h + new Rational(1, 2)), 1);
                var box = new Square(cx - h, cy - h, h * Two, l);
                if (!(box.X0 > x0 && box.X1 < x1 && box.Y0 > y0 && box.Y1 < y1)) { last = "the block does not fit inside the window"; continue; }
                last = Test(box, index);
                if (last is null) return new(_a, _b, box, h, l, Edges(box, index));
            }
            throw new CurveUnresolved($"{CrossDimensionalCodes.Unresolved}: at the singular point ({Q(_a)}, {Q(_b)}) no block down to side {G((tile / PowerOfTwo(MaximumBlockLevel - 1)).ToDouble())} passes the cone test ({last})");
        }

        private List<ExactEdge> Edges(Square box, int index)
        {
            var list = new List<ExactEdge>();
            foreach (var (vertical, value, lo, hi) in Sides(box)) list.Add(EdgeOf(_g, _x, _y, vertical, value, lo, hi, index).Edge!);
            return list;
        }

        private static (bool Vertical, Rational Value, Rational Lo, Rational Hi)[] Sides(Square box)
            => [(false, box.Y0, box.X0, box.X1), (true, box.X1, box.Y0, box.Y1), (false, box.Y1, box.X0, box.X1), (true, box.X0, box.Y0, box.Y1)];

        /// <summary>Null when the block passes; otherwise the first test it fails.</summary>
        private string? Test(Square box, int index)
        {
            Rational u0 = box.X0 - _a, u1 = box.X1 - _a, v0 = box.Y0 - _b, v1 = box.Y1 - _b;
            var u = PlanarAlgebra.Variable(_x); var v = PlanarAlgebra.Variable(_y);
            foreach (var other in _others)
                if (Place(other, _x, _y, u0, u1, v0, v1) >= 0) return "another point where the distance to the singular point is critical on the curve lies in the block";
            if (_circles is not null && !Encloser.ExcludesZero(_enclose.Of(_circles, u0, v0, box.Size))) return "a circle about the point that lies on the curve may meet the block";
            // Along the curve the tangent is T = (−f_v, f_u) and C = T·(u, v), so the distance decreases in the direction −sign(C)·T. That direction
            // points into the block across a side with outward normal n exactly when C·(T·n) > 0.
            var sides = Sides(box);
            for (var s = 0; s < 4; s++)
            {
                var (edge, problem) = EdgeOf(_g, _x, _y, sides[s].Vertical, sides[s].Value, sides[s].Lo, sides[s].Hi, index);
                if (problem is not null) return problem;
                if (edge!.Roots.Count == 0) continue;
                // T·n for the sides bottom (n = (0, −1)), right (1, 0), top (0, 1), left (−1, 0): −f_u, −f_v, f_u, f_v.
                var tn = s switch { 0 => _fu.Scale(-Rational.One), 1 => _fv.Scale(-Rational.One), 2 => _fu, _ => _fv };
                var inward = ShiftBy(ShiftBy(_c.Multiply(tn), _x, -_a), _y, -_b);
                var free = sides[s].Vertical ? _y : _x;
                var restricted = PlanarAlgebra.Univariate(PlanarAlgebra.Substitute(inward, sides[s].Vertical ? _x : _y, sides[s].Value), free);
                foreach (var root in edge.Roots)
                    if (PlanarAlgebra.SignAt(restricted, root) <= 0) return "a crossing of the block's boundary does not lead inward along the curve";
            }
            return null;
        }
    }
}
