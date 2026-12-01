using System.Net;
using System.Security.Cryptography;

namespace VoltaMathEngine.Installation;

public enum ModelDownloadState { Completed, Canceled, Failed }
public sealed record ModelDownloadResult(ModelDownloadState State, long BytesWritten, string? Diagnostic, string? Destination);

public sealed class ModelDownloadManager
{
    private readonly HttpClient _client;
    public ModelDownloadManager(HttpClient client) => _client = client ?? throw new ArgumentNullException(nameof(client));
    public async Task<ModelDownloadResult> DownloadAsync(Uri source, string destination, long requiredDiskBytes, string expectedSha256, IProgress<double>? progress = null, CancellationToken cancellationToken = default)
    {
        if (source is null || string.IsNullOrWhiteSpace(destination) || requiredDiskBytes < 0 || string.IsNullOrWhiteSpace(expectedSha256)) throw new ArgumentException("Download contract is invalid.");
        var directory = Path.GetDirectoryName(destination) ?? throw new ArgumentException("Destination directory is required.", nameof(destination));
        Directory.CreateDirectory(directory);
        var temp = destination + ".partial";
        var existing = File.Exists(temp) ? new FileInfo(temp).Length : 0;
        try
        {
            var root = new DriveInfo(Path.GetPathRoot(Path.GetFullPath(destination))!);
            if (root.AvailableFreeSpace < requiredDiskBytes) return new(ModelDownloadState.Failed, existing, "insufficient-disk-space", null);
            using var request = new HttpRequestMessage(HttpMethod.Get, source);
            if (existing > 0) request.Headers.Range = new(existing, null);
            using var response = await _client.SendAsync(request, HttpCompletionOption.ResponseHeadersRead, cancellationToken);
            if (response.StatusCode is not HttpStatusCode.OK and not HttpStatusCode.PartialContent) return new(ModelDownloadState.Failed, existing, $"http-{(int)response.StatusCode}", null);
            var append = existing > 0 && response.StatusCode == HttpStatusCode.PartialContent;
            if (!append) existing = 0;
            await using (var input = await response.Content.ReadAsStreamAsync(cancellationToken))
            await using (var output = new FileStream(temp, append ? FileMode.Append : FileMode.Create, FileAccess.Write, FileShare.None, 64 * 1024, true))
            {
                var buffer = new byte[64 * 1024]; var total = existing; int read;
                while ((read = await input.ReadAsync(buffer, cancellationToken)) > 0) { await output.WriteAsync(buffer.AsMemory(0, read), cancellationToken); total += read; progress?.Report(response.Content.Headers.ContentLength is long length && length > 0 ? (double)total / (existing + length) : 0); }
                existing = total;
            }
            string hash;
            await using (var verify = File.OpenRead(temp)) hash = Convert.ToHexString(await SHA256.HashDataAsync(verify, cancellationToken));
            if (!hash.Equals(expectedSha256, StringComparison.OrdinalIgnoreCase)) { File.Delete(temp); return new(ModelDownloadState.Failed, existing, "integrity-mismatch", null); }
            File.Move(temp, destination, true);
            progress?.Report(1);
            return new(ModelDownloadState.Completed, existing, null, destination);
        }
        catch (OperationCanceledException) { return new(ModelDownloadState.Canceled, File.Exists(temp) ? new FileInfo(temp).Length : 0, "download-canceled", null); }
        catch (HttpRequestException) { return new(ModelDownloadState.Failed, File.Exists(temp) ? new FileInfo(temp).Length : 0, "download-request-failed", null); }
    }
}
