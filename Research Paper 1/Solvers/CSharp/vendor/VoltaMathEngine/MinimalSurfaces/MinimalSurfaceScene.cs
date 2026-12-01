using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>What the 3D page draws for a minmesh call: the mesh, or no mesh and the refusal, with a line for the status bar either way.</summary>
public sealed record MinimalSurfaceSceneResult(Graph3DMesh? Mesh, string Message);

/// <summary>
/// Turns a minmesh call into the triangle mesh the 3D page draws, using the same mesh the calculator call measures, so the drawing and the reported
/// area, normals and Euler characteristic describe one object. Only static meshes are drawn.
/// </summary>
public static class MinimalSurfaceScene
{
    /// <summary>The mesh source id the 3D page gives a drawn minimal surface.</summary>
    public const string SourceId = "minimal-surface";

    /// <summary>Returns null when the input is not a minmesh call, so the page can treat it as a surface; otherwise the mesh or the refusal.</summary>
    public static MinimalSurfaceSceneResult? TryBuild(string? input)
    {
        if (!IsSurfaceCall(input)) return null;
        ExpressionNode? node;
        try { node = new MathExpressionParser().Parse(input!).Expression; }
        catch (Exception) { return null; }
        if (node is not FunctionExpression { Name: "minmesh" } call) return null;
        if (call.Arguments.Length is < 2 or > 5) return new(null, $"{MinimalSurfaceCodes.InvalidArgument}: minmesh takes 2 to 5 arguments.");
        try
        {
            var mesh = MinimalSurfaceOperations.BuildMesh(call);
            var vertices = mesh.Points.Select(p => new Graph3DMeshVertex(new Graph3DPoint(p[0], p[1], p[2]), SourceId: SourceId)).ToArray();
            var drawn = new Graph3DMesh(vertices, mesh.Triangles, [], [], 0);
            var agreement = mesh.NormalAgreement();
            var euler = mesh.Euler();
            var checks = agreement > 0.99 && (mesh.ExpectedEuler is not { } e || e == euler)
                ? "normals and Euler characteristic checked"
                : agreement <= 0.99 ? $"{MinimalSurfaceCodes.NormalMismatch}: normal agreement {MinimalSurfaceOperations.G(agreement)}" : $"{MinimalSurfaceCodes.EulerUnexpected}: V − E + F = {euler}";
            var message = string.Create(CultureInfo.InvariantCulture,
                $"{Capitalize(mesh.Title)}: {mesh.Triangles.Count} triangles, area {MinimalSurfaceOperations.G(mesh.Area())}, {checks} (floating point)");
            return new(drawn, message);
        }
        catch (MinimalSurfaceRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}"); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return new(null, $"refused: {ex.Message}");
        }
    }

    /// <summary>Whether the input starts with a minmesh call, without building it.</summary>
    public static bool IsSurfaceCall(string? input)
    {
        if (string.IsNullOrWhiteSpace(input)) return false;
        var head = input.TrimStart();
        var open = head.IndexOf('(');
        return open > 0 && head[..open].Trim() == "minmesh";
    }

    private static string Capitalize(string text) => text.Length == 0 ? text : char.ToUpperInvariant(text[0]) + text[1..];
}
