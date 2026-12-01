using System;
using System.Linq;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public void SetViewport(GeometryViewport viewport)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        Workspace.SetViewport(viewport);
        Refresh("viewport", null);
    }
    public void PanViewportPixels(double deltaScreenX, double deltaScreenY)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (!double.IsFinite(deltaScreenX) || !double.IsFinite(deltaScreenY))
            throw new ArgumentOutOfRangeException(nameof(deltaScreenX), "Viewport pan deltas must be finite.");
        var viewport = Workspace.Viewport;
        var pixelsPerWorldUnit = viewport.PixelsPerWorldUnit * viewport.DeviceScale;
        var center = GeometryCoordinate.Approximate(
            viewport.Center.X - deltaScreenX / pixelsPerWorldUnit,
            viewport.Center.Y + deltaScreenY / pixelsPerWorldUnit);
        SetViewport(new GeometryViewport(center, viewport.PixelsPerWorldUnit, viewport.DeviceScale));
    }
    public void ZoomViewportAtScreen(double screenX, double screenY, double width, double height, double factor)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (!double.IsFinite(screenX) || !double.IsFinite(screenY) || !double.IsFinite(width) || !double.IsFinite(height) || width < 0 || height < 0)
            throw new ArgumentOutOfRangeException(nameof(screenX), "Screen coordinates and canvas dimensions must be finite and non-negative.");
        if (!double.IsFinite(factor) || factor <= 0)
            throw new ArgumentOutOfRangeException(nameof(factor), "Viewport zoom factors must be finite and positive.");
        var viewport = Workspace.Viewport;
        var anchor = new GeometryCoordinateTransform(viewport).ToWorld(screenX, screenY, width, height);
        var nextScale = Math.Clamp(viewport.PixelsPerWorldUnit * factor, 1, 10_000);
        var pixelsPerWorldUnit = nextScale * viewport.DeviceScale;
        var center = GeometryCoordinate.Approximate(
            anchor.X - (screenX - width / 2) / pixelsPerWorldUnit,
            anchor.Y + (screenY - height / 2) / pixelsPerWorldUnit);
        SetViewport(new GeometryViewport(center, nextScale, viewport.DeviceScale));
    }
    public void ResetViewport()
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var current = Workspace.Viewport;
        Workspace.SetViewport(new GeometryViewport(GeometryCoordinate.Approximate(0, 0), 80, current.DeviceScale));
        Refresh("viewport-reset", null);
    }
    public GeometryOperationResult Remove(string id, bool cascade = false) { var result = Apply(() => Workspace.Remove(id, cascade), "remove"); if (result.IsSuccess) MarkGraphLinksBroken(id); return result; }
    private void RefreshGraphLinksForSource(string sourceId)
    {
        foreach (var link in _graphLinks.Values.Where(link => string.Equals(link.SourceId, sourceId, StringComparison.Ordinal) || link.Export?.Dependencies.Contains(sourceId, StringComparer.Ordinal) == true).ToArray())
            RefreshGraphLink(link);
    }

    private void RefreshAllGraphLinks()
    {
        foreach (var link in _graphLinks.Values.ToArray())
            RefreshGraphLink(link);
    }

    private void MarkGraphLinksBroken(string removedSourceId)
    {
        foreach (var link in _graphLinks.Values.Where(link => string.Equals(link.SourceId, removedSourceId, StringComparison.Ordinal) || link.Export?.Dependencies.Contains(removedSourceId, StringComparer.Ordinal) == true).ToArray())
        {
            var broken = (link with { Status = GeometryGraphLinkStatus.Broken, Diagnostic = "graph-source-missing", SourceRevision = Workspace.Revision }).Validate();
            _graphLinks[broken.LinkId] = broken;
            GraphLinkChanged?.Invoke(broken);
        }
    }
    public void BeginTool(GeometryToolKind tool) { Workspace.BeginTool(tool); Refresh("begin-tool", null); }
    public void CancelTool() { Workspace.CancelTool(); Refresh("cancel-tool", null); }
    public GeometryImportResult ImportJson(string json)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        GeometryImportResult? imported = null;
        var operation = _history.Execute(() =>
        {
            imported = GeometryImportEngine.ImportJson(Workspace, json);
            return imported.IsSuccess ? GeometryOperationResult.Success() : GeometryOperationResult.Failure(imported.Diagnostics.ToArray());
        });
        Refresh("import", operation.IsSuccess ? null : operation.Diagnostics.Count > 0 ? operation.Diagnostics[0].Message : null);
        return imported!;
    }

    public string Save() => Workspace.Serialize();
    public MathDocument CaptureDocument(DocumentIdentity? documentId = null, string title = "Geometry")
    {
        if (string.IsNullOrWhiteSpace(title)) throw new ArgumentException("A Geometry document title is required.", nameof(title));
        var now = DateTimeOffset.UtcNow;
        return new(documentId ?? DocumentIdentity.Create(), new DocumentMetadata(title, now, now, "geometry-workspace"), Save());
    }
    public static GeometryPage Load(string json) => new GeometryPage(GeometryWorkspace.FromJson(json));
    public MathDocument SaveDocument(DocumentIdentity? documentId = null, string title = "Geometry")
    {
        LastSavedDocument = CaptureDocument(documentId, title);
        Refresh("save", null);
        return LastSavedDocument;
    }
    public static GeometryPage LoadDocument(MathDocument document)
    {
        ArgumentNullException.ThrowIfNull(document);
        document.Validate();
        if (!StringComparer.Ordinal.Equals(document.Metadata.Type, "geometry-workspace")) throw new ArgumentException("The document is not a Geometry workspace document.");
        return Load(document.CanonicalContent);
    }
}
