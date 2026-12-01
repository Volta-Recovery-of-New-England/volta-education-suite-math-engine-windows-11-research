namespace VoltaMathEngine.Polytopes;

/// <summary>
/// The codes that the polytope calls refuse or qualify a result with. A refusal is written as the code, a colon and a sentence, so a program can
/// match the code and a person can read the reason. The consistency codes (Euler, diamond, Dehn–Sommerville, bipolar, tiling, fit, Simpson,
/// reciprocity) are raised by checkers that run on every result, so a wrong computation is reported rather than returned.
/// </summary>
public static class PolytopeCodes
{
    /// <summary>A malformed request: a ragged point list, a bad count, a missing argument.</summary>
    public const string InvalidArgument = "invalid:argument";

    // ---- the exact polytope object

    /// <summary>A decimal number was given; polytopes are exact, so coordinates must be integers or fractions.</summary>
    public const string FloatInputRejected = "float-input-rejected";
    /// <summary>The inequalities have no common solution.</summary>
    public const string Empty = "empty";
    /// <summary>The inequalities admit a ray; the witness ray is given.</summary>
    public const string Unbounded = "unbounded";
    /// <summary>The polytope lies in a proper affine subspace; written degenerate-dimension:k with its dimension k.</summary>
    public const string DegenerateDimension = "degenerate-dimension";
    /// <summary>Some input points are not vertices and were dropped from the vertex list.</summary>
    public const string NonextremeInputDropped = "nonextreme-input-dropped";
    /// <summary>The exhaustive vertex or facet enumeration would examine more subsets than the cap allows.</summary>
    public const string SizeCapExceeded = "size-cap-exceeded";

    // ---- face lattice

    /// <summary>The face lattice would have more faces than the cap allows.</summary>
    public const string LatticeSizeCap = "lattice-size-cap";
    /// <summary>The alternating sum of the f-vector is not 1 − (−1)^d.</summary>
    public const string EulerViolated = "euler-violated";
    /// <summary>An interval of length two in the lattice does not have exactly two middle elements.</summary>
    public const string DiamondViolated = "diamond-violated";

    // ---- f-, h- and g-vectors

    /// <summary>The h-vector is defined here for simplicial polytopes; a simple polytope is answered through its polar.</summary>
    public const string NotSimplicial = "not-simplicial";
    /// <summary>h_i ≠ h_{d−i} for some i.</summary>
    public const string DehnSommervilleViolated = "dehn-sommerville-violated";
    /// <summary>Some h_i is negative.</summary>
    public const string HNegative = "h-negative";
    /// <summary>The vector fails the g-theorem conditions (Dehn–Sommerville, nonnegativity and the Macaulay conditions on the g-vector), which together are necessary and sufficient for the f-vector of a simplicial polytope.</summary>
    public const string NotAnFVector = "not-an-f-vector-of-a-simplicial-polytope";

    // ---- cyclic polytopes and the Upper Bound Theorem

    /// <summary>A polytope has more faces than the cyclic polytope with as many vertices.</summary>
    public const string UbtExceeded = "ubt-exceeded";
    /// <summary>A d-polytope needs at least d + 1 vertices.</summary>
    public const string TooFewVertices = "n-less-than-d+1";
    /// <summary>The stacking point was not beyond exactly one facet.</summary>
    public const string StackFailed = "stack-failed";
    /// <summary>Deciding which polytopes attain the upper bound (the neighborly ones) is not provided.</summary>
    public const string UbtEqualityCase = "unsupported:ubt-equality-case";

    // ---- Steinitz and Balinski

    /// <summary>The graph conditions of Steinitz's theorem hold; the realization itself is a Tutte embedding, not a lift.</summary>
    public const string NecessaryConditionsHold = "necessary-conditions-hold";
    /// <summary>Lifting a planar embedding to a 3-polytope (the Maxwell–Cremona step) is not provided.</summary>
    public const string SteinitzLift = "unsupported:steinitz-lift";
    /// <summary>The graph is not planar.</summary>
    public const string Nonplanar = "nonplanar";
    /// <summary>The graph is not 3-connected.</summary>
    public const string Not3Connected = "not-3-connected";
    /// <summary>The Tutte embedding has crossing edges or a nonconvex face.</summary>
    public const string TutteCheckFailed = "tutte-check-failed";
    /// <summary>The chosen outer cycle is not placed as a strictly convex polygon.</summary>
    public const string OuterFaceNotConvex = "outer-face-not-convex";
    /// <summary>The graph of a d-polytope is less than d-connected.</summary>
    public const string BalinskiViolated = "balinski-violated";

    // ---- polarity

    /// <summary>The polar is defined with the origin in the interior; recenter or translate first.</summary>
    public const string OriginNotInterior = "origin-not-interior";
    /// <summary>The polar of the polar is not the polytope.</summary>
    public const string BipolarMismatch = "bipolar-mismatch";
    /// <summary>The f-vector of the polar is not the reversed f-vector.</summary>
    public const string ReversalMismatch = "reversal-mismatch";

    // ---- named families

    /// <summary>No family by that name.</summary>
    public const string UnknownName = "unknown-name";
    /// <summary>The constructed polytope does not have the catalogued f-vector.</summary>
    public const string CatalogueMismatch = "catalogue-mismatch";
    /// <summary>The coordinates need a number field other than the rationals and Q(√5).</summary>
    public const string AlgebraicField = "unsupported:algebraic-field";

    // ---- projections and Schlegel diagrams

    /// <summary>The Schlegel center is not beyond exactly the chosen facet.</summary>
    public const string BadCenter = "bad-center";
    /// <summary>The cells of the Schlegel diagram do not tile the projected facet.</summary>
    public const string TilingMismatch = "tiling-mismatch";
    /// <summary>The projection is not of full rank on the polytope.</summary>
    public const string ProjectionSingular = "projection-singular";

    // ---- triangulations and shellings

    /// <summary>The search found no shelling order.</summary>
    public const string NoShellingFound = "no-shelling-found";
    /// <summary>The simplices of a triangulation do not add up to the volume.</summary>
    public const string VolumeMismatch = "volume-mismatch";

    // ---- Minkowski sums and mixed volumes

    /// <summary>The mixed volumes from the polynomial fit disagree with the facet-sum formula or with the sampled volumes.</summary>
    public const string FitInconsistent = "fit-inconsistent";
    /// <summary>Mixed volumes are provided in dimensions 2 and 3.</summary>
    public const string VolumeDimension = "unsupported:volume-dimension";

    // ---- Ehrhart theory

    /// <summary>The polytope has a vertex that is not a lattice point; the Ehrhart function is a quasi-polynomial.</summary>
    public const string NonLatticePolytope = "non-lattice-polytope";
    /// <summary>Too few values were counted to determine every constituent of the quasi-polynomial.</summary>
    public const string PeriodNotDetermined = "period-not-determined";
    /// <summary>L(−t) ≠ (−1)^d L°(t).</summary>
    public const string ReciprocityViolated = "reciprocity-violated";
    /// <summary>The leading coefficient of the Ehrhart polynomial is not the volume.</summary>
    public const string LeadingCoefficientMismatch = "leading-coefficient-mismatch";
    /// <summary>Brion's formula is evaluated here for simple polytopes whose vertex cones are unimodular.</summary>
    public const string NonunimodularBrion = "unsupported:nonunimodular-brion";
    /// <summary>The sum of Brion's vertex-cone terms differs from the direct sum over the lattice points.</summary>
    public const string BrionMismatch = "brion-mismatch";

    // ---- rigidity and the Dehn invariant

    /// <summary>The rigidity matrix has rank below dn − d(d+1)/2; a nontrivial infinitesimal motion exists.</summary>
    public const string Flexible = "flexible";
    /// <summary>A dihedral angle has a cosine that is not rational.</summary>
    public const string IrrationalCos = "unsupported:irrational-cos";
    /// <summary>Two dihedral angle classes are both irrational multiples of π; their rational independence is not decided.</summary>
    public const string RationalMultipleUndecided = "rational-multiple-undecided";
    /// <summary>The framework has fewer than d + 1 affinely independent joints.</summary>
    public const string DegenerateFramework = "degenerate-framework";

    // ---- collision and cross-sections

    /// <summary>The plane misses the polytope.</summary>
    public const string SectionEmpty = "empty";
    /// <summary>The plane meets the polytope only on its boundary; written touching:vertex, touching:edge or touching:face.</summary>
    public const string Touching = "touching";

    /// <summary>The contact witness points do not lie in the bodies, or their distance is not the computed one.</summary>
    public const string WitnessMismatch = "witness-mismatch";
    /// <summary>The plane normal is zero.</summary>
    public const string DegenerateNormal = "degenerate-normal";
    /// <summary>Simpson's rule on the slice areas disagrees with the volume.</summary>
    public const string SimpsonMismatch = "simpson-mismatch";
    /// <summary>Cross-sections and collision queries are provided in three dimensions.</summary>
    public const string Dimension = "unsupported:dimension";
}
