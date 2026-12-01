using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>The window of new coordinates over which a transformation is declared valid. It is used to sample the sign of the Jacobian.</summary>
public sealed record CoordinateWindow(string Variable, double Lower, double Upper);

public enum JacobianSign { Positive, Negative, Zero, Mixed, Unknown }

/// <summary>
/// A map from new coordinates to the old ones, with the convention it follows written down. The convention identifier is stable and distinct
/// for every convention, so two spherical systems that reuse the same letters can never be confused.
/// </summary>
public sealed record CoordinateTransformation
{
    public CoordinateTransformation(string conventionId, string name, VectorFunction map, ImmutableArray<string> oldVariables, string convention,
        ExpressionNode? documentedJacobian, ImmutableArray<CoordinateWindow> window)
    {
        if (string.IsNullOrWhiteSpace(conventionId)) throw new ArgumentException("A transformation needs a convention identifier.", nameof(conventionId));
        if (map.OutputDimension != oldVariables.Length) throw new ArgumentException("The map must produce one component for each old variable.", nameof(map));
        ConventionId = conventionId;
        Name = name;
        Map = map;
        OldVariables = oldVariables;
        Convention = convention;
        DocumentedJacobian = documentedJacobian;
        Window = window.IsDefault ? [] : window;
    }

    public string ConventionId { get; }
    public string Name { get; }

    /// <summary>The old coordinates as functions of the new ones. Column order is the new variable order.</summary>
    public VectorFunction Map { get; }

    public ImmutableArray<string> OldVariables { get; }
    public ImmutableArray<string> NewVariables => Map.Variables;
    public string Convention { get; }

    /// <summary>The signed Jacobian determinant of the map as published for a named system. Null for a custom map, which needs the matrix provider.</summary>
    public ExpressionNode? DocumentedJacobian { get; }

    public ImmutableArray<CoordinateWindow> Window { get; }

    /// <summary>Rewrites conditions on the old coordinates as conditions on the new ones.</summary>
    public ImmutableArray<ExpressionNode> ConvertConstraints(IEnumerable<ExpressionNode> constraints)
        => [.. constraints.Select(c => Ex.SimplifyKeeping(Substitute(c), []))];

    internal ExpressionNode Substitute(ExpressionNode expression)
    {
        var temporaries = OldVariables.Select(static (_, i) => "zz_old" + i).ToArray();
        var current = expression;
        for (var i = 0; i < OldVariables.Length; i++) current = Ex.Substitute(current, OldVariables[i], Ex.Sym(temporaries[i]));
        for (var i = 0; i < OldVariables.Length; i++) current = Ex.Substitute(current, temporaries[i], Map.Components[i]);
        return current;
    }
}

/// <summary>The named coordinate systems, each with its published convention and closed-form Jacobian.</summary>
public static class CoordinateTransformations
{
    public const string PolarId = "polar.r-theta.principal-angle";
    public const string CylindricalId = "cylindrical.r-theta-z.principal-angle";
    public const string SphericalPolarFirstId = "spherical.rho-theta-phi.iso";
    public const string SphericalAzimuthFirstId = "spherical.rho-theta-phi.azimuth-first";

    private static ExpressionNode P(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is not null ? parsed.Expression : throw new InvalidOperationException("Cannot parse '" + text + "'.");
    }

    private static ImmutableArray<CoordinateWindow> Window(params (string Name, double Lower, double Upper)[] windows) => [.. windows.Select(static w => new CoordinateWindow(w.Name, w.Lower, w.Upper))];

    public static CoordinateTransformation Polar { get; } = new(PolarId, "Polar",
        VectorFunction.Parse(["r*cos(theta)", "r*sin(theta)"], ["r", "theta"]), ["x", "y"],
        "x = r cos(theta), y = r sin(theta), with r >= 0 and theta measured counterclockwise from the positive x axis, taken in [0, 2*pi).",
        P("r"), Window(("r", 0, 5), ("theta", 0, 2 * Math.PI)));

    public static CoordinateTransformation Cylindrical { get; } = new(CylindricalId, "Cylindrical",
        VectorFunction.Parse(["r*cos(theta)", "r*sin(theta)", "z"], ["r", "theta", "z"]), ["x", "y", "z"],
        "x = r cos(theta), y = r sin(theta), z = z, with r >= 0 and theta in [0, 2*pi). The planar part is the polar convention.",
        P("r"), Window(("r", 0, 5), ("theta", 0, 2 * Math.PI), ("z", -5, 5)));

    public static CoordinateTransformation SphericalPolarFirst { get; } = new(SphericalPolarFirstId, "Spherical, polar angle first",
        VectorFunction.Parse(["rho*sin(theta)*cos(phi)", "rho*sin(theta)*sin(phi)", "rho*cos(theta)"], ["rho", "theta", "phi"]), ["x", "y", "z"],
        "ISO and physics convention: theta is the polar angle from the positive z axis in [0, pi], phi is the azimuth in [0, 2*pi). "
        + "x = rho sin(theta) cos(phi), y = rho sin(theta) sin(phi), z = rho cos(theta).",
        P("rho^2*sin(theta)"), Window(("rho", 0, 5), ("theta", 0, Math.PI), ("phi", 0, 2 * Math.PI)));

    /// <summary>The mathematics-textbook spherical convention that swaps the roles of theta and phi. Its orientation is opposite to the polar-first system.</summary>
    public static CoordinateTransformation SphericalAzimuthFirst { get; } = new(SphericalAzimuthFirstId, "Spherical, azimuth first",
        VectorFunction.Parse(["rho*cos(theta)*sin(phi)", "rho*sin(theta)*sin(phi)", "rho*cos(phi)"], ["rho", "theta", "phi"]), ["x", "y", "z"],
        "Mathematics-text convention: theta is the azimuth in [0, 2*pi), phi is the polar angle from the positive z axis in [0, pi]. "
        + "x = rho cos(theta) sin(phi), y = rho sin(theta) sin(phi), z = rho cos(phi). The coordinate triple has the opposite orientation to the polar-first system.",
        P("-rho^2*sin(phi)"), Window(("rho", 0, 5), ("theta", 0, 2 * Math.PI), ("phi", 0, Math.PI)));

    public static ImmutableArray<CoordinateTransformation> All { get; } = [Polar, Cylindrical, SphericalPolarFirst, SphericalAzimuthFirst];

    public static CoordinateTransformation? Find(string conventionId) => All.FirstOrDefault(t => string.Equals(t.ConventionId, conventionId, StringComparison.Ordinal));

    /// <summary>A custom map. Its Jacobian is not published, so the determinant comes from the matrix provider.</summary>
    public static CoordinateTransformation Custom(string conventionId, string name, VectorFunction map, IReadOnlyList<string> oldVariables, string convention, IEnumerable<CoordinateWindow>? window = null)
        => new(conventionId, name, map, [.. oldVariables], convention, null, [.. window ?? []]);

    // ---- standard regions in the new coordinates ----

    private static IteratedLevel Level(string variable, ExpressionNode lower, ExpressionNode upper) => new(variable, lower, upper);
    private static readonly ExpressionNode TwoPi = Ex.Mul(Ex.Int(2), Ex.Sym("pi"));

    /// <summary>The disk of the given radius about the origin as polar bounds.</summary>
    public static ImmutableArray<IteratedLevel> Disk(ExpressionNode radius) => [Level("r", Ex.Int(0), radius), Level("theta", Ex.Int(0), TwoPi)];

    public static ImmutableArray<IteratedLevel> Annulus(ExpressionNode inner, ExpressionNode outer) => [Level("r", inner, outer), Level("theta", Ex.Int(0), TwoPi)];

    /// <summary>The solid cylinder of the given radius with z from zero to the height, as cylindrical bounds.</summary>
    public static ImmutableArray<IteratedLevel> Cylinder(ExpressionNode radius, ExpressionNode height)
        => [Level("r", Ex.Int(0), radius), Level("theta", Ex.Int(0), TwoPi), Level("z", Ex.Int(0), height)];

    /// <summary>The ball of the given radius about the origin as spherical bounds in the polar-first convention.</summary>
    public static ImmutableArray<IteratedLevel> Ball(ExpressionNode radius)
        => [Level("rho", Ex.Int(0), radius), Level("theta", Ex.Int(0), Ex.Sym("pi")), Level("phi", Ex.Int(0), TwoPi)];
}

/// <summary>What happened when an integral was rewritten in new coordinates.</summary>
public enum ChangeOfVariablesStatus { Rewritten, Refused, ProviderUnavailable }

public sealed record ChangeOfVariablesResult(ChangeOfVariablesStatus Status, string ConventionId, IteratedIntegral Original, IteratedIntegral? Rewritten,
    ExpressionNode? SignedJacobian, ExpressionNode? Factor, JacobianSign Sign, bool? DocumentedMatchesNumeric, string Orientation, string? Diagnostic = null)
{
    public bool IsRewritten => Status == ChangeOfVariablesStatus.Rewritten && Rewritten is not null;
}

/// <summary>The result of checking a rewritten integral against the original.</summary>
public sealed record TransformationVerification(bool JacobianChecked, double MaximumJacobianError, int JacobianSamples, CalculusStatus Status,
    double? OriginalValue, double? RewrittenValue, NumericalAgreement Agreement, string? Diagnostic = null)
{
    /// <summary>True only when both integrals were evaluated and agree, and the documented Jacobian matched the numeric determinant.</summary>
    public bool Verified => Agreement == NumericalAgreement.Agrees && JacobianChecked;
}

/// <summary>
/// Rewrites an iterated integral in new coordinates. The factor multiplied in is the absolute value of the signed Jacobian determinant, found
/// from the sign sampled over the declared window; a map that changes sign over its window is refused, not guessed at.
/// </summary>
public sealed class ChangeOfVariables(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;

    public ChangeOfVariablesResult Apply(IteratedIntegral original, CoordinateTransformation transformation, IReadOnlyList<IteratedLevel> newLevels)
    {
        ArgumentNullException.ThrowIfNull(original);
        ArgumentNullException.ThrowIfNull(transformation);
        string Orientation(JacobianSign sign) => sign switch
        {
            JacobianSign.Positive => "The map preserves orientation, so the factor is the Jacobian determinant.",
            JacobianSign.Negative => "The map reverses orientation, so the factor is the negated Jacobian determinant.",
            _ => "The sign of the Jacobian determinant was not established, so the factor is its absolute value."
        };
        ChangeOfVariablesResult Refuse(string reason, JacobianSign sign = JacobianSign.Unknown, ChangeOfVariablesStatus status = ChangeOfVariablesStatus.Refused, ExpressionNode? jacobian = null)
            => new(status, transformation.ConventionId, original, null, jacobian, null, sign, null, Orientation(sign), reason);

        if (!original.Variables.OrderBy(static v => v, StringComparer.Ordinal).SequenceEqual(transformation.OldVariables.OrderBy(static v => v, StringComparer.Ordinal), StringComparer.Ordinal))
            return Refuse("The integral is over (" + string.Join(", ", original.Variables) + ") but the transformation starts from (" + string.Join(", ", transformation.OldVariables) + ").");
        if (!newLevels.Select(static l => l.Variable).OrderBy(static v => v, StringComparer.Ordinal).SequenceEqual(transformation.NewVariables.OrderBy(static v => v, StringComparer.Ordinal), StringComparer.Ordinal))
            return Refuse("The new bounds must integrate exactly the variables (" + string.Join(", ", transformation.NewVariables) + ").");

        var jacobianOperator = new JacobianOperator(_options);
        var matrix = jacobianOperator.Jacobian(transformation.Map);
        if (!matrix.IsExact) return Refuse("The Jacobian matrix of the map could not be formed" + (matrix.Diagnostic is null ? "." : ": " + matrix.Diagnostic));

        ExpressionNode? signed = transformation.DocumentedJacobian;
        if (signed is null)
        {
            var determinant = jacobianOperator.Determinant(matrix);
            if (determinant.Status == CalculusStatus.ProviderUnavailable) return Refuse("A custom map needs the matrix provider for its Jacobian determinant.", status: ChangeOfVariablesStatus.ProviderUnavailable);
            if (!determinant.IsExact) return Refuse("The Jacobian determinant could not be computed" + (determinant.Diagnostic is null ? "." : ": " + determinant.Diagnostic));
            signed = determinant.Value;
        }

        var (sign, documentedMatches, signNote) = Sample(transformation, matrix.Matrix!, signed!);
        if (sign == JacobianSign.Mixed) return Refuse("The Jacobian determinant changes sign over the declared window, so the map folds the region and is not a change of variables there. " + signNote, sign, jacobian: signed);
        if (sign == JacobianSign.Zero) return Refuse("The Jacobian determinant vanishes over the declared window. " + signNote, sign, jacobian: signed);
        if (documentedMatches == false) return Refuse("The published Jacobian disagrees with the determinant of the map's own derivative matrix. " + signNote, sign, jacobian: signed);

        var factor = sign switch
        {
            JacobianSign.Positive => signed!,
            JacobianSign.Negative => Ex.Neg(signed!),
            _ => Ex.Fn("abs", signed!)
        };
        var body = Ex.SimplifyKeeping(Ex.Mul(transformation.Substitute(original.Integrand), factor), []);
        IteratedIntegral rewritten;
        try { rewritten = new IteratedIntegral(body, [.. newLevels]); }
        catch (ArgumentException e) { return Refuse(e.Message, sign, jacobian: signed); }
        return new(ChangeOfVariablesStatus.Rewritten, transformation.ConventionId, original, rewritten, signed, Ex.SimplifyKeeping(factor, []), sign, documentedMatches, Orientation(sign));
    }

    /// <summary>Samples the numeric determinant over the window to establish its sign, and compares it with the published expression.</summary>
    internal static (JacobianSign Sign, bool? DocumentedMatches, string Note) Sample(CoordinateTransformation transformation, ExpressionMatrix matrix, ExpressionNode documented)
    {
        var names = transformation.NewVariables;
        if (transformation.Window.Length != names.Length || names.Any(n => transformation.Window.All(w => w.Variable != n)))
            return (JacobianSign.Unknown, null, "No sampling window is declared for every new variable.");
        var entries = new Func<double[], double>[matrix.RowCount][];
        for (var i = 0; i < matrix.RowCount; i++)
        {
            entries[i] = new Func<double[], double>[matrix.ColumnCount];
            for (var j = 0; j < matrix.ColumnCount; j++)
                if (!DoubleFunction.TryCompileN(matrix[i, j], names, out entries[i][j]!)) return (JacobianSign.Unknown, null, "A Jacobian entry cannot be compiled for sampling.");
        }
        if (!DoubleFunction.TryCompileN(documented, names, out var documentedFunction)) return (JacobianSign.Unknown, null, "The Jacobian cannot be compiled for sampling.");

        var windows = names.Select(n => transformation.Window.First(w => w.Variable == n)).ToArray();
        const int perAxis = 5;
        var total = (int)Math.Pow(perAxis, names.Length);
        int positive = 0, negative = 0, zero = 0;
        var maxError = 0.0;
        for (var index = 0; index < total; index++)
        {
            var point = new double[names.Length];
            var rest = index;
            for (var d = 0; d < names.Length; d++)
            {
                var step = rest % perAxis;
                rest /= perAxis;
                point[d] = windows[d].Lower + (windows[d].Upper - windows[d].Lower) * (step + 1) / (perAxis + 1);
            }
            var numeric = NumericDeterminant(entries.Select(row => row.Select(e => e(point)).ToArray()).ToArray());
            var published = documentedFunction(point);
            if (!double.IsFinite(numeric) || !double.IsFinite(published)) return (JacobianSign.Unknown, null, "The Jacobian is not finite at a sampled point.");
            maxError = Math.Max(maxError, Math.Abs(numeric - published) / Math.Max(1.0, Math.Abs(numeric)));
            if (Math.Abs(numeric) < 1e-12) zero++; else if (numeric > 0) positive++; else negative++;
        }
        var note = "Sampled " + total + " points; largest relative gap between the published and numeric determinant is " + maxError.ToString("G3", System.Globalization.CultureInfo.InvariantCulture) + ".";
        var sign = zero == total ? JacobianSign.Zero : positive > 0 && negative > 0 ? JacobianSign.Mixed : zero > 0 ? JacobianSign.Unknown : positive > 0 ? JacobianSign.Positive : JacobianSign.Negative;
        return (sign, maxError <= 1e-8, note);
    }

    /// <summary>A determinant by elimination with partial pivoting. It checks the published Jacobians and is not offered as a matrix feature.</summary>
    internal static double NumericDeterminant(double[][] matrix)
    {
        var n = matrix.Length;
        var a = matrix.Select(static r => (double[])r.Clone()).ToArray();
        var determinant = 1.0;
        for (var c = 0; c < n; c++)
        {
            var pivot = c;
            for (var r = c + 1; r < n; r++) if (Math.Abs(a[r][c]) > Math.Abs(a[pivot][c])) pivot = r;
            if (Math.Abs(a[pivot][c]) < 1e-300) return 0.0;
            if (pivot != c) { (a[pivot], a[c]) = (a[c], a[pivot]); determinant = -determinant; }
            determinant *= a[c][c];
            for (var r = c + 1; r < n; r++)
            {
                var m = a[r][c] / a[c][c];
                for (var k = c; k < n; k++) a[r][k] -= m * a[c][k];
            }
        }
        return determinant;
    }
}

/// <summary>Checks a rewritten integral by evaluating it and the original independently and comparing the values.</summary>
public sealed class TransformationVerifier(MultivariableOptions? options = null, MultipleIntegralProfile? profile = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly MultipleIntegralProfile? _profile = profile;

    public TransformationVerification Verify(ChangeOfVariablesResult change, CoordinateTransformation transformation)
    {
        ArgumentNullException.ThrowIfNull(change);
        if (!change.IsRewritten)
            return new(false, 0, 0, CalculusStatus.Unevaluated, null, null, NumericalAgreement.NotChecked, "There is no rewritten integral to verify: " + change.Diagnostic);
        var jacobian = new JacobianOperator(_options).Jacobian(transformation.Map);
        var jacobianChecked = false;
        var error = 0.0;
        var samples = 0;
        if (jacobian.IsExact && change.SignedJacobian is not null
            && DoubleFunction.TryCompileN(change.SignedJacobian, transformation.NewVariables, out var published))
        {
            var entries = new Func<double[], double>?[jacobian.Matrix!.RowCount][];
            var compiled = true;
            for (var i = 0; i < entries.Length && compiled; i++)
            {
                entries[i] = new Func<double[], double>?[jacobian.Matrix.ColumnCount];
                for (var j = 0; j < entries[i].Length; j++) compiled &= DoubleFunction.TryCompileN(jacobian.Matrix[i, j], transformation.NewVariables, out entries[i][j]!);
            }
            if (compiled)
            {
                var rng = new Random(20240601);
                for (var s = 0; s < 40; s++)
                {
                    var point = transformation.NewVariables.Select(n =>
                    {
                        var w = transformation.Window.FirstOrDefault(window => window.Variable == n) ?? new CoordinateWindow(n, -1, 1);
                        return w.Lower + (w.Upper - w.Lower) * (0.02 + 0.96 * rng.NextDouble());
                    }).ToArray();
                    var numeric = ChangeOfVariables.NumericDeterminant(entries.Select(row => row.Select(e => e!(point)).ToArray()).ToArray());
                    var value = published(point);
                    if (!double.IsFinite(numeric) || !double.IsFinite(value)) continue;
                    error = Math.Max(error, Math.Abs(numeric - value) / Math.Max(1.0, Math.Abs(numeric)));
                    samples++;
                }
                jacobianChecked = samples > 0 && error <= 1e-8;
            }
        }

        var integrator = new MultipleIntegrator(_options, _profile);
        var original = integrator.Integrate(change.Original);
        var rewritten = integrator.Integrate(change.Rewritten!);
        var originalValue = original.Approximate;
        var rewrittenValue = rewritten.Approximate;
        if (original.Status == CalculusStatus.ProviderUnavailable || rewritten.Status == CalculusStatus.ProviderUnavailable)
            return new(jacobianChecked, error, samples, CalculusStatus.ProviderUnavailable, originalValue, rewrittenValue, NumericalAgreement.NotChecked,
                "An integral needed the quadrature provider, which is not registered.");
        if (originalValue is null || rewrittenValue is null)
            return new(jacobianChecked, error, samples, CalculusStatus.Unevaluated, originalValue, rewrittenValue, NumericalAgreement.NotChecked,
                "One of the two integrals could not be evaluated: " + (original.Diagnostic ?? rewritten.Diagnostic));
        var allowance = 1e-5 * Math.Max(1.0, Math.Abs(originalValue.Value));
        var agrees = Math.Abs(originalValue.Value - rewrittenValue.Value) <= allowance;
        return new(jacobianChecked, error, samples, CalculusStatus.Exact, originalValue, rewrittenValue, agrees ? NumericalAgreement.Agrees : NumericalAgreement.Disagrees,
            agrees ? null : "The original and the rewritten integral disagree.");
    }
}
