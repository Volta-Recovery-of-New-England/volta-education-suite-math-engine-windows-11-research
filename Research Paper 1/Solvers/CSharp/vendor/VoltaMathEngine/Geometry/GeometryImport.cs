using System.Text.Json;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Geometry;

public sealed record GeometryImportDocument(
    int Version = 1,
    IReadOnlyList<GeometryConstructionObject>? Shapes = null,
    IReadOnlyList<GeometryConstructionObject>? Relations = null,
    IReadOnlyList<GeometryConstructionObject>? CoreTools = null)
{
    public IReadOnlyList<GeometryConstructionObject> ImportedShapes => Shapes ?? [];
    public IReadOnlyList<GeometryConstructionObject> ImportedRelations => Relations ?? [];
    public IReadOnlyList<GeometryConstructionObject> ImportedCoreTools => CoreTools ?? [];

    public GeometryImportDocument Validate()
    {
        if (Version != 1) throw new ArgumentException("Only geometry import version 1 is supported.", nameof(Version));
        ValidateCategory(ImportedShapes, expectConstraint: false, "shapes");
        ValidateCategory(ImportedRelations, expectConstraint: true, "relations");
        ValidateCategory(ImportedCoreTools, expectConstraint: false, "core tools");
        var identities = ImportedShapes.Concat(ImportedRelations).Concat(ImportedCoreTools).Select(item => item.Identity.Id).ToArray();
        if (identities.Length != identities.Distinct(StringComparer.Ordinal).Count()) throw new ArgumentException("Imported geometry identities must be unique.");
        return this;
    }

    private static void ValidateCategory(IEnumerable<GeometryConstructionObject> objects, bool expectConstraint, string category)
    {
        foreach (var item in objects)
        {
            item.Validate();
            if ((item.Kind == GeometryObjectKind.Constraint) != expectConstraint)
                throw new ArgumentException($"Imported {category} contain an object with the wrong geometry kind.");
        }
    }
}

public sealed record GeometryImportResult(bool IsSuccess, int ImportedShapes, int ImportedRelations, int ImportedCoreTools, IReadOnlyList<GeometryDiagnostic> Diagnostics)
{
    public int ImportedCount => ImportedShapes + ImportedRelations + ImportedCoreTools;
    public static GeometryImportResult Failure(params GeometryDiagnostic[] diagnostics) => new(false, 0, 0, 0, diagnostics);
}

public static class GeometryImportEngine
{
    public static GeometryImportResult ImportJson(GeometryWorkspace workspace, string json, JsonSerializerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        if (string.IsNullOrWhiteSpace(json)) return GeometryImportResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "geometry-import-empty", "The geometry import document is empty."));
        try
        {
            var document = JsonSerializer.Deserialize<GeometryImportDocument>(json, options ?? DefaultJsonOptions);
            return document is null ? GeometryImportResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "geometry-import-empty", "The geometry import document is empty.")) : Import(workspace, document);
        }
        catch (JsonException exception)
        {
            return GeometryImportResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "geometry-import-invalid-json", exception.Message));
        }
        catch (ArgumentException exception)
        {
            return GeometryImportResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "geometry-import-invalid-document", exception.Message));
        }
    }

    public static GeometryImportResult Import(GeometryWorkspace workspace, GeometryImportDocument document)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        ArgumentNullException.ThrowIfNull(document);
        try { document.Validate(); }
        catch (ArgumentException exception) { return GeometryImportResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "geometry-import-invalid-document", exception.Message)); }

        var snapshot = workspace.Snapshot();
        var pending = document.ImportedShapes.Concat(document.ImportedRelations).Concat(document.ImportedCoreTools).ToList();
        var available = workspace.ConstructionGraph.Objects.Keys.ToHashSet(StringComparer.Ordinal);
        var imported = 0;
        while (pending.Count > 0)
        {
            var ready = pending.Where(item => item.Dependencies.All(available.Contains)).ToArray();
            if (ready.Length == 0)
            {
                workspace.Restore(snapshot);
                var missing = pending.SelectMany(item => item.Dependencies.Where(dependency => !available.Contains(dependency))).Distinct(StringComparer.Ordinal).ToArray();
                return GeometryImportResult.Failure(new GeometryDiagnostic(missing.Length > 0 ? GeometryDiagnosticKind.MissingDependency : GeometryDiagnosticKind.CyclicDependency, missing.Length > 0 ? "geometry-import-missing-dependency" : "geometry-import-cyclic-dependency", missing.Length > 0 ? "An imported object references an unavailable geometry identity." : "Imported geometry contains a dependency cycle.", missing));
            }

            foreach (var item in ready)
            {
                var result = workspace.AddImportedConstruction(item);
                if (!result.IsSuccess)
                {
                    workspace.Restore(snapshot);
                    return GeometryImportResult.Failure(result.Diagnostics.ToArray());
                }
                available.Add(item.Identity.Id);
                pending.Remove(item);
                imported++;
            }
        }

        return new(true, document.ImportedShapes.Count, document.ImportedRelations.Count, document.ImportedCoreTools.Count, []);
    }

    private static JsonSerializerOptions DefaultJsonOptions => new() { PropertyNameCaseInsensitive = true, Converters = { new JsonStringEnumConverter() } };
}
