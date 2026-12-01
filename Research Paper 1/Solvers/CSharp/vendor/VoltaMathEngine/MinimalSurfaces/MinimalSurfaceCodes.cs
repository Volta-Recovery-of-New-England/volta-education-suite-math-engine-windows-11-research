namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>
/// The codes that minimal and constant-mean-curvature surface calls refuse or qualify a result with. A refusal is written as the code, a colon and
/// a sentence; a qualifying code appears the same way at the start of a note.
/// </summary>
public static class MinimalSurfaceCodes
{
    /// <summary>A malformed request: a missing argument, a value that is not a number, or a name the call does not know.</summary>
    public const string InvalidArgument = "invalid:argument";

    // ---- Weierstrass data

    /// <summary>The data pass every exact check: Σφₖ² ≡ 0, Φ is holomorphic away from the ends, and the induced metric never vanishes there.</summary>
    public const string Minimal = "minimal:closed-form";

    /// <summary>Σφₖ² is not identically zero, so the map is not conformal and the surface is not minimal; the sum is returned.</summary>
    public const string NotConformal = "not-conformal:sum-phi-sq-nonzero";

    /// <summary>At a point that is not an end the orders do not satisfy ord(dh) = |ord(g)|: Φ has a pole or the metric vanishes there.</summary>
    public const string Irregular = "irregular:order-mismatch";

    /// <summary>A point declared to be an end is not a pole of Φ, so it is an ordinary interior point.</summary>
    public const string DeclaredEndRegular = "declared-end-regular";

    /// <summary>g or dh is not a rational function of z with Gaussian rational coefficients, or its degree passes the cap.</summary>
    public const string NonRationalData = "unsupported:non-rational-data";

    /// <summary>g or dh depends on the conjugate of z, so it is not holomorphic.</summary>
    public const string NonholomorphicData = "unsupported:nonholomorphic-data";

    /// <summary>g is constant, so the Gauss map is constant and the surface is a piece of a plane.</summary>
    public const string DegeneratePlane = "degenerate:plane";

    // ---- representation and periods

    /// <summary>A period of Re Φ around a pole is not zero, so X = Re ∫Φ depends on the path.</summary>
    public const string PeriodNonzero = "period-nonzero:multivalued";

    /// <summary>The straight path of integration passes through a pole of Φ.</summary>
    public const string PathHitsPole = "path-hits-pole";

    /// <summary>A quadrature did not reach its stated tolerance within its node cap.</summary>
    public const string QuadratureUnconverged = "quadrature-unconverged";

    // ---- associate family

    /// <summary>At one of the requested angles a period Re(e^{iθ}·2πi·Res Φ) is not zero.</summary>
    public const string MultivaluedAtAngle = "multivalued:period-at-angle";

    /// <summary>A continuous sweep of the associate angle was asked for; this engine evaluates a finite list of angles only.</summary>
    public const string ContinuousMorph = "unsupported:continuous-morph";

    /// <summary>The associate surface did not keep the metric or the Gauss map within 1e-12.</summary>
    public const string IsometryCheckFailed = "isometry-check-failed";

    /// <summary>More angles were requested than the call accepts.</summary>
    public const string AngleCountCap = "angle-count-cap";

    // ---- Gauss map and total curvature

    /// <summary>The Jorge–Meeks and Gackstatter formulas are quoted from a secondary source; the original papers were not checked.</summary>
    public const string SourceSecondary = "source:secondary-unverified-original";

    /// <summary>Completeness of the surface is taken from the input, not checked.</summary>
    public const string CompletenessDeclared = "hypothesis:completeness-declared";

    /// <summary>The total curvature −4πd from the degree of g agrees with a quadrature of K dA.</summary>
    public const string FiniteTotalCurvature = "finite-total-curvature:degree-and-quadrature-agree";

    /// <summary>The quadrature of K dA disagrees with −4πd beyond 1e-8.</summary>
    public const string QuadratureDegreeMismatch = "quadrature-degree-mismatch";

    /// <summary>The Gauss map is not rational (the helicoid's e^ζ), so it has no finite degree and the total curvature is infinite.</summary>
    public const string NoFiniteDegree = "unsupported:no-finite-degree";

    /// <summary>A classification statement (that every surface with some property is a given one) was asked for; none is proved here.</summary>
    public const string ClassificationClaim = "unsupported:classification-claim";

    // ---- classical examples

    /// <summary>The engine's integral of Φ disagrees with the catalogued closed form beyond 1e-12.</summary>
    public const string ClosedFormMismatch = "closed-form-mismatch";

    /// <summary>A surface whose Weierstrass data this engine has not verified against a primary source (Costa, Schwarz P and D).</summary>
    public const string DataUnverified = "unsupported:data-unverified";

    /// <summary>A sweep over a family parameter was asked for; give one value.</summary>
    public const string ParameterSweep = "unsupported:parameter-sweep";

    // ---- triply periodic nodal approximations

    /// <summary>A nodal level set approximates a triply periodic minimal surface; it is not itself minimal.</summary>
    public const string NotMinimal = "approximation:not-minimal";

    /// <summary>The refinement ratio is outside [3, 5] or the finest step changed the area by more than 1e-2 relatively.</summary>
    public const string GridUnconverged = "grid-unconverged";

    /// <summary>The level set is empty: the level lies outside the range of the nodal function on the grid.</summary>
    public const string LevelEmptyOrFull = "level-empty-or-full";

    /// <summary>The genus and connectivity of the level set are not computed.</summary>
    public const string TopologyUnchecked = "topology-unchecked";

    /// <summary>The coarea estimate of the area and the marching-tetrahedra Richardson estimate differ by more than 1e-4 relatively.</summary>
    public const string CoareaMismatch = "coarea-mismatch";

    /// <summary>Exact Weierstrass data of a triply periodic surface was asked for; only nodal approximations are offered.</summary>
    public const string ExactWeierstrassTpms = "unsupported:exact-weierstrass-tpms";

    // ---- Plateau's problem

    /// <summary>The boundary is a Jordan curve, so a disc-type solution exists by the Douglas–Radó theorem; it is not computed.</summary>
    public const string PlateauExistence = "plateau:existence-by-cited-theorem";

    /// <summary>The polyline meets itself, so it is not a Jordan curve.</summary>
    public const string PlateauNotJordan = "plateau:not-jordan";

    /// <summary>The coaxial circles are too far apart for any catenoid to span them.</summary>
    public const string PlateauNoCatenoid = "plateau:no-catenoid";

    /// <summary>Two catenoids span the coaxial circles.</summary>
    public const string PlateauTwoCatenoids = "plateau:two-catenoids";

    /// <summary>The separation is the critical one, where the two catenoids merge.</summary>
    public const string PlateauOneCatenoid = "plateau:one-catenoid-tangent";

    /// <summary>A general Plateau solver was asked for; this engine has none.</summary>
    public const string GeneralSolver = "unsupported:general-solver";

    // ---- Bernstein

    /// <summary>The function does not satisfy the minimal surface equation; the residual is returned.</summary>
    public const string NotASolution = "not-a-solution";

    /// <summary>An affine function on the whole plane: a plane, as Bernstein's theorem requires.</summary>
    public const string BernsteinPlane = "bernstein:consistent-plane";

    /// <summary>A solution on a domain that is not the whole plane, so Bernstein's theorem says nothing.</summary>
    public const string DomainNotEntire = "minimal-graph:domain-not-entire";

    /// <summary>A function declared entire and minimal that is not affine; Bernstein's theorem rules this out, so the input is wrong.</summary>
    public const string InputContradiction = "contradiction:input-error";

    /// <summary>A graph over more than two variables was given; only the two-variable equation is checked.</summary>
    public const string HigherDimension = "unsupported:higher-dimension";

    /// <summary>A non-smooth function was given; weak solutions are not checked.</summary>
    public const string WeakSolution = "unsupported:weak-solution";

    // ---- Delaunay surfaces

    /// <summary>The first integral was not conserved to 1e-9 along the integrated profile.</summary>
    public const string IntegrationDrift = "integration-drift";

    /// <summary>4Hc &gt; 1: the first integral has no real profile curve.</summary>
    public const string NoRealProfile = "no-real-profile";

    /// <summary>The nodoid profile turns back on itself, so it is not the graph of a function of the axis coordinate.</summary>
    public const string ProfileNotGraph = "profile-not-graph";

    /// <summary>A constant-mean-curvature surface that is not a surface of revolution was asked for.</summary>
    public const string NonRevolutionCmc = "unsupported:non-revolution-CMC";

    // ---- first variation of area

    /// <summary>The numerical first variation of area is zero within 1e-6.</summary>
    public const string Critical = "critical:within-tol";

    /// <summary>The surface is not critical for area: H is not zero and the first variation matches −∫2Hφ dA.</summary>
    public const string NonCritical = "noncritical:H-nonzero";

    /// <summary>The test function does not have compact support inside the surface: the surface is not closed in its second parameter.</summary>
    public const string VariationNotCompact = "variation-not-compact";

    /// <summary>The second variation (the Jacobi operator) was asked for; it is not computed.</summary>
    public const string SecondVariation = "unsupported:second-variation";

    /// <summary>The surface is not orientable, so a normal variation is not defined.</summary>
    public const string NonOrientable = "non-orientable";

    /// <summary>The finite-difference derivative of area and the first-variation formula −∫2Hφ dA disagree beyond the tolerance.</summary>
    public const string FirstVariationMismatch = "first-variation-mismatch";

    // ---- Morse index

    /// <summary>The index is a value cited from the literature, not computed.</summary>
    public const string IndexCited = "index:cited-value";

    /// <summary>The index is infinite because the total curvature is infinite (Fischer-Colbrie).</summary>
    public const string IndexInfinite = "index:infinite-by-total-curvature";

    /// <summary>Only an upper bound is known.</summary>
    public const string IndexBound = "index:bound-only";

    /// <summary>A stated hypothesis is used and not checked.</summary>
    public const string HypothesisDeclared = "hypothesis:declared-not-checked";

    /// <summary>No index is known to this engine for the surface.</summary>
    public const string IndexUnknown = "index:unknown";

    /// <summary>The family parameter is outside the range for which the cited value is proved.</summary>
    public const string OutsideCitedRange = "unsupported:outside-cited-range";

    /// <summary>The spectrum of the Jacobi operator was asked for; it is not computed.</summary>
    public const string JacobiOperator = "unsupported:jacobi-operator";

    // ---- static meshes

    /// <summary>The mesh was built and passed its normal and Euler characteristic checks.</summary>
    public const string MeshOk = "mesh:ok";

    /// <summary>An animated mesh was asked for; only static frames are built.</summary>
    public const string Animation = "unsupported:animation";

    /// <summary>The parameter domain contains an end (a pole of Φ) away from a punctured centre.</summary>
    public const string DomainContainsEnd = "domain-contains-end";

    /// <summary>The parameter domain contains a branch point, where the metric vanishes.</summary>
    public const string DomainContainsBranchPoint = "domain-contains-branch-point";

    /// <summary>A triangle normal disagrees with the analytic normal: the smallest dot product is 0.99 or less.</summary>
    public const string NormalMismatch = "normal-mismatch";

    /// <summary>The Euler characteristic of the mesh is not the one its parameter domain has.</summary>
    public const string EulerUnexpected = "euler-unexpected";

    /// <summary>The mesh would have more cells than the cap.</summary>
    public const string MeshCapExceeded = "mesh-cap-exceeded";
}

/// <summary>A refusal raised inside minimal surface code and reported as the code, a colon and the message.</summary>
internal sealed class MinimalSurfaceRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
