using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Calculus.Amp;

internal enum SweptSingularityKind { Pole, BranchPoint }

/// <summary>
/// One singularity of the amplitude and the winding number the producer assigned to it: the number of times the closed loop C − D (original contour, then the
/// deformed contour backwards, closed through the valleys) goes round it. Every singularity is listed, including those with winding 0, so the replay can
/// check that none was left out. <see cref="Order"/> is the pole order (zero for a branch point).
/// </summary>
internal sealed record SweptSingularity(SweptSingularityKind Kind, Complex Point, int Order, int Winding);

/// <summary>
/// Recomputes the winding number of C − D about each listed singularity without using the producer's method. The producer counts signed crossings of a
/// horizontal ray with its own polyline (<see cref="VoltaMathEngine.Transforms.Conformal.Contour.WindingAbout"/>). This replay rebuilds the loop from the
/// problem and the certificate's descent paths, closes it with circular arcs inside the valleys, and integrates d arg(z − p) along it: each piece is
/// subdivided until the argument change across every step is below π/4 and the step is short compared with its distance from p. A descent-path step is
/// subdivided at a point re-solved onto the path's level set Im F = const (by Newton's method on F(z) = target), not at the chord midpoint, so the integral
/// follows the true path rather than the producer's polyline. The total divided by 2π is rounded only when it is within 0.05 of an integer.
/// <para>
/// The closure is sound for a singularity p when the last sample of every descent path in the loop lies outside the disk |z| ≤ r, r = max(R, |p|), with
/// Re F below −Σ|c_k|·r^k, R being the radius on which the descent tails are certified (<see cref="PhaseGeometry.TerminalRadius"/>). Σ|c_k|·r^k bounds |F| on
/// that disk and Re F only decreases along a descent path, so beyond its last sample the path never returns to the disk; it also stays inside the
/// hill-bounded sector of its valley. The true tails, the radial lines and arcs used here and the arcs at infinity therefore bound regions inside annular
/// sectors outside the disk, about which the winding is 0.
/// </para>
/// </summary>
internal static class SaddleWindingVerifier
{
    internal const string VerificationCode = "inconclusive:winding-verification";
    internal const string MismatchCode = "inconclusive:winding-mismatch";

    private const int MaxDepth = 60;
    private const double Tolerance = 0.05;

    /// <summary>Null when every listed winding is confirmed; otherwise a refusal code with its reason.</summary>
    internal static string? Check(SaddlePointProblem problem, DeformationCertificate cert)
    {
        var poles = cert.Windings.Where(w => w.Kind == SweptSingularityKind.Pole).ToList();
        if (problem.Denominator.Degree >= 1 || poles.Count > 0)
        {
            var listed = CheckPolesAreTheRootsOfD(problem.Denominator, poles);
            if (listed is not null) return listed;
        }
        var branchListed = CheckBranchPoints(problem, cert);
        if (branchListed is not null) return branchListed;
        if (cert.Windings.Count == 0) return null;
        var recomputed = Recompute(problem, cert, cert.Windings.Select(w => w.Point).ToList(), out var failure);
        if (recomputed is null) return failure;
        for (var i = 0; i < cert.Windings.Count; i++)
        {
            var s = cert.Windings[i];
            if (recomputed[i] != s.Winding)
                return $"{MismatchCode} (the certificate gives winding {s.Winding} about {Format(s.Point)}; integrating d arg(z − p) along the loop gives {recomputed[i]})";
        }
        return null;
    }

    /// <summary>
    /// The winding number of the loop C − D about each point, or null with a refusal code when it cannot be decided. Every descent path in the loop must be
    /// certified, at its last sample, to stay outside the disk about the origin through the point (and at least the terminal disk) from there on.
    /// </summary>
    internal static int[]? Recompute(SaddlePointProblem problem, DeformationCertificate cert, IReadOnlyList<Complex> points, out string? failure)
    {
        failure = null;
        var g = PhaseGeometry.Create(problem.Phase, problem.RotationOverPi);
        var loop = BuildLoop(problem, cert, g, points, out failure);
        if (loop is null) return null;
        var result = new int[points.Count];
        for (var i = 0; i < points.Count; i++)
        {
            var p = points[i];
            var r = Math.Max(g.TerminalRadius, Complex.Abs(p));
            // Re F < −Σ|c_k|·r^k is impossible on the disk |z| ≤ r, so it also places the sample outside the disk.
            if (!double.IsFinite(r) || loop.Tails.Any(z => !(g.F(z).Real < -g.BoundOnDisk(r))))
            {
                failure = $"{VerificationCode} (a descent path is not certified to stay outside the disk |z| ≤ {r:G6} through {Format(p)} beyond its last sample)";
                return null;
            }
            var total = 0.0;
            foreach (var piece in loop.Pieces)
            {
                if (!Accumulate(g, piece, p, 0, ref total))
                {
                    failure = $"{VerificationCode} (the argument of z − {Format(p)} could not be followed along the loop; the point is too close to a contour or a descent path)";
                    return null;
                }
            }
            var turns = total / (2 * Math.PI);
            var nearest = Math.Round(turns);
            if (!(Math.Abs(turns - nearest) <= Tolerance))
            {
                failure = $"{VerificationCode} (the argument change about {Format(p)} is {turns:G6} turns, not within {Tolerance} of an integer)";
                return null;
            }
            result[i] = (int)nearest;
        }
        return result;
    }

    // ---------------------------------------------------------------- loop

    /// <summary>A piece of the closed loop: a straight segment, an arc of a circle about the origin, or a chord of a descent path on the level Im F = level.</summary>
    private abstract record Piece(Complex A, Complex B);

    private sealed record Line(Complex A, Complex B) : Piece(A, B);

    private sealed record Arc(double Radius, double From, double Sweep) : Piece(Complex.FromPolarCoordinates(Radius, From), Complex.FromPolarCoordinates(Radius, From + Sweep));

    private sealed record PathChord(Complex A, Complex B, double Level) : Piece(A, B);

    /// <summary>A traced stretch of the deformed contour from one radius-R point to the next (or to a finite end), with its valley at each infinite end.</summary>
    private sealed record Stretch(List<Piece> Pieces, int? FromValley, int? ToValley);

    /// <summary>The closed loop, and the last sample of every descent path in it, beyond which the loop replaces the path by a radial line.</summary>
    private sealed record Loop(List<Piece> Pieces, IReadOnlyList<Complex> Tails);

    private static Loop? BuildLoop(SaddlePointProblem problem, DeformationCertificate cert, PhaseGeometry g, IReadOnlyList<Complex> points, out string? failure)
    {
        failure = null;
        if (cert.Chain is not { } chain)
        {
            failure = $"{VerificationCode} (the certificate has no chain of descent paths to close the loop with)";
            return null;
        }

        // The finite vertices of C, as the problem defines it.
        var vertices = (problem.ContourWaypoints ?? []).Select(ToComplex).ToList();
        if (problem.ContourWaypoints is null && problem.Start is ContourEnd.AtInfinity && problem.End is ContourEnd.AtInfinity) vertices.Add(Complex.Zero);
        var startPoint = problem.Start is ContourEnd.AtPoint sp ? ToComplex(sp.Point) : (Complex?)null;
        var endPoint = problem.End is ContourEnd.AtPoint ep ? ToComplex(ep.Point) : (Complex?)null;

        var used = new List<DescentPath>();
        DescentPath? startPath = null, endPath = null;
        if (startPoint is not null && (startPath = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.StartPoint)) is null) { failure = Missing("start"); return null; }
        if (endPoint is not null && (endPath = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.EndPoint)) is null) { failure = Missing("end"); return null; }
        if (startPath is not null) used.Add(startPath);
        if (endPath is not null) used.Add(endPath);
        var chainPaths = new List<(DescentPath Head, DescentPath Tail, int Orientation, Complex Saddle)>();
        foreach (var (index, orientation) in chain)
        {
            var head = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.Saddle && p.SaddleIndex == index && p.Branch == 1);
            var tail = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.Saddle && p.SaddleIndex == index && p.Branch == -1);
            if (head is null || tail is null || index < 0 || index >= cert.Saddles.Count) { failure = Missing("chain"); return null; }
            chainPaths.Add((head, tail, orientation, cert.Saddles[index].Point));
            used.Add(head);
            used.Add(tail);
        }
        foreach (var path in used)
            if (path.Termination != DescentTermination.Valley || path.Samples.Count == 0 || !g.IsTerminal(path.Samples[^1], out var v) || v != path.Valley)
            {
                failure = $"{VerificationCode} (a descent path in the chain does not end at a certified valley point)";
                return null;
            }

        // The closing radius lies far beyond every vertex, sample and point, so the rays of C beyond it stay inside their valleys' sectors.
        var reach = g.TerminalRadius;
        foreach (var z in vertices) reach = Math.Max(reach, Complex.Abs(z));
        foreach (var z in points) reach = Math.Max(reach, Complex.Abs(z));
        foreach (var z in new[] { startPoint, endPoint }.OfType<Complex>()) reach = Math.Max(reach, Complex.Abs(z));
        foreach (var path in used) foreach (var z in path.Samples) reach = Math.Max(reach, Complex.Abs(z));
        var radius = 16 * (reach + 1);

        // C from its start to its end, ending at radius R for an infinite end.
        var cPoints = new List<Complex>();
        if (startPoint is { } s0) cPoints.Add(s0);
        else
        {
            var anchor = vertices.Count > 0 ? vertices[0] : endPoint!.Value;
            cPoints.Add(OnCircle(anchor, PhaseGeometry.UnitPhase(((ContourEnd.AtInfinity)problem.Start).AngleOverPi), radius));
        }
        cPoints.AddRange(vertices);
        if (endPoint is { } e0) cPoints.Add(e0);
        else
        {
            var anchor = vertices.Count > 0 ? vertices[^1] : startPoint!.Value;
            cPoints.Add(OnCircle(anchor, PhaseGeometry.UnitPhase(((ContourEnd.AtInfinity)problem.End).AngleOverPi), radius));
        }

        // D from its start to its end, as stretches between radius-R points.
        var stretches = new List<Stretch>();
        if (startPath is not null)
        {
            var pieces = Chords(startPath.Samples, startPath.SourceValue.Imaginary);
            pieces.Add(new Line(startPath.Samples[^1], Outward(startPath.Samples[^1], radius)));
            stretches.Add(new(pieces, null, startPath.Valley));
        }
        foreach (var (head, tail, orientation, saddle) in chainPaths)
        {
            var level = head.SourceValue.Imaginary;
            var forward = new List<Complex>(Enumerable.Reverse(tail.Samples)) { saddle };
            forward.AddRange(head.Samples);
            if (orientation == -1) forward.Reverse();
            var pieces = new List<Piece> { new Line(Outward(forward[0], radius), forward[0]) };
            pieces.AddRange(Chords(forward, level));
            pieces.Add(new Line(forward[^1], Outward(forward[^1], radius)));
            stretches.Add(new(pieces, orientation == -1 ? head.Valley : tail.Valley, orientation == -1 ? tail.Valley : head.Valley));
        }
        if (endPath is not null)
        {
            var reversed = Enumerable.Reverse(endPath.Samples).ToList();
            var pieces = new List<Piece> { new Line(Outward(reversed[0], radius), reversed[0]) };
            pieces.AddRange(Chords(reversed, endPath.SourceValue.Imaginary));
            stretches.Add(new(pieces, endPath.Valley, null));
        }
        if (stretches.Count == 0)
        {
            failure = $"{VerificationCode} (the deformed contour is empty)";
            return null;
        }

        // D as one chain of pieces, joined at radius R by arcs inside the shared valley.
        var dPieces = new List<Piece>(stretches[0].Pieces);
        for (var i = 1; i < stretches.Count; i++)
        {
            var from = stretches[i - 1];
            var to = stretches[i];
            if (from.ToValley is not { } m || to.FromValley != m)
            {
                failure = $"{VerificationCode} (consecutive stretches of the deformed contour do not meet in one valley)";
                return null;
            }
            var arc = ValleyArc(g, m, from.Pieces[^1].B, to.Pieces[0].A, radius);
            if (arc is null) { failure = ArcFailure(); return null; }
            dPieces.Add(arc);
            dPieces.AddRange(to.Pieces);
        }

        // The loop: C forwards, then D backwards, closed by arcs in the end and start valleys.
        var loop = new List<Piece>();
        for (var i = 0; i + 1 < cPoints.Count; i++) loop.Add(new Line(cPoints[i], cPoints[i + 1]));
        if (endPoint is null)
        {
            var arc = ValleyArc(g, cert.EndValley ?? -1, cPoints[^1], dPieces[^1].B, radius);
            if (arc is null || stretches[^1].ToValley != cert.EndValley) { failure = ArcFailure(); return null; }
            loop.Add(arc);
        }
        else if (Complex.Abs(dPieces[^1].B - endPoint.Value) > 1e-9 * (1 + Complex.Abs(endPoint.Value)))
        {
            failure = $"{VerificationCode} (the end's descent path does not start at the contour end)";
            return null;
        }
        for (var i = dPieces.Count - 1; i >= 0; i--) loop.Add(Reverse(dPieces[i]));
        if (startPoint is null)
        {
            var arc = ValleyArc(g, cert.StartValley ?? -1, dPieces[0].A, cPoints[0], radius);
            if (arc is null || stretches[0].FromValley != cert.StartValley) { failure = ArcFailure(); return null; }
            loop.Add(arc);
        }
        else if (Complex.Abs(dPieces[0].A - startPoint.Value) > 1e-9 * (1 + Complex.Abs(startPoint.Value)))
        {
            failure = $"{VerificationCode} (the start's descent path does not start at the contour end)";
            return null;
        }
        return new Loop(loop, used.Select(p => p.Samples[^1]).ToList());
    }

    private static string Missing(string what) => $"{VerificationCode} (the certificate does not record the {what} descent paths needed to close the loop)";

    private static string ArcFailure() => $"{VerificationCode} (an end of the loop at the closing radius is not inside the hill-bounded sector of its valley)";

    private static List<Piece> Chords(IReadOnlyList<Complex> samples, double level)
    {
        var pieces = new List<Piece>();
        for (var i = 0; i + 1 < samples.Count; i++) pieces.Add(new PathChord(samples[i], samples[i + 1], level));
        return pieces;
    }

    private static Complex Outward(Complex z, double radius) => Complex.FromPolarCoordinates(radius, z.Phase);

    /// <summary>The point a + L·u with L &gt; 0 and |a + L·u| = R.</summary>
    private static Complex OnCircle(Complex anchor, Complex direction, double radius)
    {
        var b = (Complex.Conjugate(anchor) * direction).Real;
        var length = -b + Math.Sqrt(b * b - anchor.Magnitude * anchor.Magnitude + radius * radius);
        return anchor + length * direction;
    }

    /// <summary>
    /// The arc of |z| = R from one point to another the short way, when both lie strictly inside the sector between the hill centres either side of valley m
    /// (|arg z − φ_m| &lt; π/n). That sector is at most a half-plane, so the short arc stays inside it.
    /// </summary>
    private static Arc? ValleyArc(PhaseGeometry g, int valley, Complex from, Complex to, double radius)
    {
        if (valley < 0 || valley >= g.Degree) return null;
        var centre = Math.PI * PhaseGeometry.ToDouble(g.ValleyCentresOverPi[valley]);
        var half = Math.PI / g.Degree;
        var a = Math.IEEERemainder(from.Phase - centre, 2 * Math.PI);
        var b = Math.IEEERemainder(to.Phase - centre, 2 * Math.PI);
        if (!(Math.Abs(a) < 0.95 * half) || !(Math.Abs(b) < 0.95 * half)) return null;
        return new Arc(radius, centre + a, b - a);
    }

    private static Piece Reverse(Piece piece) => piece switch
    {
        Line l => new Line(l.B, l.A),
        Arc a => new Arc(a.Radius, a.From + a.Sweep, -a.Sweep),
        PathChord c => new PathChord(c.B, c.A, c.Level),
        _ => throw new InvalidOperationException(),
    };

    // ---------------------------------------------------------------- argument integration

    /// <summary>
    /// Adds the change of arg(z − p) along one piece. The step is accepted when its principal argument change is below π/4 and its length is less than half its
    /// distance from p (so the true curve, which stays near its chord, cannot pass round p); otherwise the piece is split at a point on the true curve.
    /// </summary>
    private static bool Accumulate(PhaseGeometry g, Piece piece, Complex p, int depth, ref double total)
    {
        var da = piece.A - p;
        var db = piece.B - p;
        if (da == Complex.Zero || db == Complex.Zero) return false;
        var change = (db / da).Phase;
        var length = Complex.Abs(piece.B - piece.A);
        var exact = piece is Line;
        if (Math.Abs(change) < Math.PI / 4 && (exact || length < 0.5 * Distance(p, piece.A, piece.B)))
        {
            total += change;
            return true;
        }
        if (depth >= MaxDepth) return false;
        var split = Split(g, piece);
        if (split is null) return false;
        return Accumulate(g, split.Value.First, p, depth + 1, ref total) && Accumulate(g, split.Value.Second, p, depth + 1, ref total);
    }

    private static (Piece First, Piece Second)? Split(PhaseGeometry g, Piece piece)
    {
        switch (piece)
        {
            case Line l:
                {
                    var m = (l.A + l.B) / 2;
                    return (new Line(l.A, m), new Line(m, l.B));
                }
            case Arc a:
                return (new Arc(a.Radius, a.From, a.Sweep / 2), new Arc(a.Radius, a.From + a.Sweep / 2, a.Sweep / 2));
            case PathChord c:
                {
                    var guess = (c.A + c.B) / 2;
                    var target = new Complex((g.F(c.A).Real + g.F(c.B).Real) / 2, c.Level);
                    var z = guess;
                    var converged = false;
                    for (var i = 0; i < 40; i++)
                    {
                        var d = g.FPrime(z);
                        if (d == Complex.Zero) break;
                        var step = (g.F(z) - target) / d;
                        z -= step;
                        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) break;
                        if (Complex.Abs(g.F(z) - target) <= 1e-13 * g.Magnitude(z) || Complex.Abs(step) <= 1e-15 * (1 + Complex.Abs(z))) { converged = true; break; }
                    }
                    if (!converged || Complex.Abs(z - guess) > 0.5 * Complex.Abs(c.B - c.A)) return null;
                    return (new PathChord(c.A, z, c.Level), new PathChord(z, c.B, c.Level));
                }
            default:
                return null;
        }
    }

    private static double Distance(Complex p, Complex a, Complex b)
    {
        var ab = b - a;
        var length2 = ab.Real * ab.Real + ab.Imaginary * ab.Imaginary;
        var t = length2 == 0 ? 0 : Math.Clamp(((p - a) * Complex.Conjugate(ab)).Real / length2, 0, 1);
        return Complex.Abs(p - (a + t * ab));
    }

    // ---------------------------------------------------------------- listed singularities

    /// <summary>The listed poles must be distinct roots of D whose orders add up to deg D, so none is left out.</summary>
    private static string? CheckPolesAreTheRootsOfD(RPoly denominator, IReadOnlyList<SweptSingularity> poles)
    {
        var d = denominator.Coefficients.Select(c => new Complex(PhaseGeometry.ToDouble(c), 0)).ToArray();
        var total = 0;
        foreach (var pole in poles)
        {
            if (pole.Order < 1) return $"{MismatchCode} (a listed pole has order {pole.Order})";
            var size = d.Select((c, k) => Complex.Abs(c) * Math.Pow(Complex.Abs(pole.Point), k)).Sum();
            if (!(Complex.Abs(PhaseGeometry.Horner(d, pole.Point)) <= 1e-7 * size)) return $"{MismatchCode} ({Format(pole.Point)} is listed as a pole but is not a root of the denominator)";
            total += pole.Order;
        }
        for (var i = 0; i < poles.Count; i++)
            for (var j = i + 1; j < poles.Count; j++)
                if (Complex.Abs(poles[i].Point - poles[j].Point) <= 1e-9 * (1 + Complex.Abs(poles[i].Point))) return $"{MismatchCode} (a pole is listed twice)";
        var degree = Math.Max(denominator.Degree, 0);
        if (total != degree) return $"{MismatchCode} (the listed pole orders add up to {total}, but the denominator has degree {degree})";
        return null;
    }

    /// <summary>
    /// The listed branch points must be exactly the problem's branch factors, each once. A branch point with nonzero winding carries a cut term along its
    /// steepest-descent path, so that path must be recorded, start at the point, end in a certified valley, and stay clear of the original contour (rebuilt
    /// here with its infinite ends as rays); otherwise the cut it stands for would cross C and the branch on C would not be the one stated.
    /// </summary>
    private static string? CheckBranchPoints(SaddlePointProblem problem, DeformationCertificate cert)
    {
        var listed = cert.Windings.Where(w => w.Kind == SweptSingularityKind.BranchPoint).ToList();
        var factors = problem.BranchFactors.Select(f => ToComplex(f.Point)).ToList();
        if (listed.Count != factors.Count)
            return $"{MismatchCode} (the certificate lists {listed.Count} branch points, but the amplitude has {factors.Count})";
        foreach (var b in factors)
            if (listed.Count(w => Complex.Abs(w.Point - b) <= 1e-12 * (1 + Complex.Abs(b))) != 1)
                return $"{MismatchCode} (branch point {Format(b)} is not listed exactly once)";
        if (listed.All(w => w.Winding == 0)) return null;

        var g = PhaseGeometry.Create(problem.Phase, problem.RotationOverPi);
        var original = new List<Complex> { problem.Start is ContourEnd.AtPoint sp ? ToComplex(sp.Point) : Complex.Zero };
        original.AddRange((problem.ContourWaypoints ?? []).Select(ToComplex));
        if (problem.ContourWaypoints is null && problem.Start is ContourEnd.AtInfinity && problem.End is ContourEnd.AtInfinity) original.Add(Complex.Zero);
        original.Add(problem.End is ContourEnd.AtPoint ep ? ToComplex(ep.Point) : Complex.Zero);
        var contour = SaddlePointBranches.ContourPieces(problem, original);
        foreach (var s in listed.Where(w => w.Winding != 0))
        {
            var path = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.BranchPoint && p.Samples.Count > 0 && Complex.Abs(p.Samples[0] - s.Point) <= 1e-12 * (1 + Complex.Abs(s.Point)));
            if (path is null || path.Termination != DescentTermination.Valley || !g.IsTerminal(path.Samples[^1], out var v) || v != path.Valley)
                return $"{MismatchCode} (branch point {Format(s.Point)} has winding {s.Winding} but no recorded steepest-descent path from it to a certified valley)";
            var cut = SaddlePointBranches.CutOf(path, g);
            if (CutGeometry.Distance(cut, contour) < 1e-3 * (1 + Complex.Abs(s.Point)))
                return $"{SaddleBranchCodes.CutCrossesContour} (the recorded cut from branch point {Format(s.Point)} meets the original contour)";
        }
        return null;
    }

    private static Complex ToComplex(ComplexRational z) => new(PhaseGeometry.ToDouble(z.Re), PhaseGeometry.ToDouble(z.Im));

    private static string Format(Complex p) => $"{p.Real:G6}{(p.Imaginary < 0 ? "-" : "+")}{Math.Abs(p.Imaginary):G6}i";
}
