using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>Result status, ordered strongest to weakest. A combined result carries the weakest status of its parts.</summary>
internal enum AmpStatus { Exact, Certified, OProven, Estimate, Numerical, Formal }

internal static class AmpStatusRules
{
    internal static AmpStatus Weakest(params AmpStatus[] parts) => parts.Length == 0 ? AmpStatus.Formal : parts.Max();

    /// <summary>A claim whose certificate has not been replayed by the independent verifier is never above formal.</summary>
    internal static AmpStatus Effective(AmpStatus claimed, VerificationResult? replay) =>
        replay is { Verdict: VerificationVerdict.Valid } ? claimed : AmpStatus.Formal;
}

/// <summary>
/// Canonical text form of the rational antiderivative certificate. Every number is an exact rational written n or n/d, so no floating-point value can appear.
/// The envelope names the format and version, the producing feature, the canonical input, and the constant field with its zero-test method.
/// </summary>
internal static class AntiderivativeCertificateFormat
{
    internal const string Format = "amp.antiderivative.rational";
    internal const int Version = 1;

    internal static string Write(RationalAntiderivative cert)
    {
        var sb = new StringBuilder();
        sb.Append("format: ").Append(Format).Append('\n');
        sb.Append("version: ").Append(Version.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("producer: AMP1.2\n");
        sb.Append("constantField: Q\n");
        sb.Append("zeroTest: exact-rational\n");
        sb.Append("inputNumerator: ").Append(Poly(cert.InputNumerator)).Append('\n');
        sb.Append("inputDenominator: ").Append(Poly(cert.InputDenominator)).Append('\n');
        sb.Append("polynomial: ").Append(Poly(cert.Polynomial)).Append('\n');
        sb.Append("hermiteNumerator: ").Append(Poly(cert.HermiteNumerator)).Append('\n');
        sb.Append("hermiteDenominator: ").Append(Poly(cert.HermiteDenominator)).Append('\n');
        foreach (var log in cert.Logs)
        {
            sb.Append("log: modulus=").Append(Poly(log.Modulus));
            foreach (var c in log.Argument) sb.Append(" | ").Append(Poly(c));
            sb.Append('\n');
        }
        return sb.ToString();
    }

    /// <summary>Parses the canonical text, rejecting any wrong format, version, constant field, zero-test, or non-rational token.</summary>
    internal static bool TryRead(string text, out RationalAntiderivative cert, out string error)
    {
        cert = null!;
        var fields = new Dictionary<string, string>();
        var logs = new List<LogTerm>();
        try
        {
            foreach (var raw in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
            {
                var idx = raw.IndexOf(": ", StringComparison.Ordinal);
                if (idx < 0) { error = $"Malformed line: {raw}"; return false; }
                var key = raw[..idx];
                var value = raw[(idx + 2)..];
                if (key == "log")
                {
                    const string prefix = "modulus=";
                    if (!value.StartsWith(prefix, StringComparison.Ordinal)) { error = "Malformed log line."; return false; }
                    var parts = value[prefix.Length..].Split(" | ");
                    logs.Add(new(ParsePoly(parts[0]), parts.Skip(1).Select(ParsePoly).ToList()));
                }
                else if (!fields.TryAdd(key, value)) { error = $"Duplicate field {key}."; return false; }
            }
            if (!fields.TryGetValue("format", out var f) || f != Format) { error = "Unknown certificate format."; return false; }
            if (!fields.TryGetValue("version", out var v) || v != Version.ToString(CultureInfo.InvariantCulture)) { error = "Unsupported certificate version."; return false; }
            if (!fields.TryGetValue("constantField", out var cf) || cf != "Q") { error = "Unsupported constant field."; return false; }
            if (!fields.TryGetValue("zeroTest", out var zt) || zt != "exact-rational") { error = "Unsupported zero-test method."; return false; }
            foreach (var required in new[] { "producer", "inputNumerator", "inputDenominator", "polynomial", "hermiteNumerator", "hermiteDenominator" })
                if (!fields.ContainsKey(required)) { error = $"Missing field {required}."; return false; }
            cert = new(ParsePoly(fields["inputNumerator"]), ParsePoly(fields["inputDenominator"]), ParsePoly(fields["polynomial"]),
                ParsePoly(fields["hermiteNumerator"]), ParsePoly(fields["hermiteDenominator"]), logs);
            error = "";
            return true;
        }
        catch (FormatException ex)
        {
            error = ex.Message;
            return false;
        }
    }

    private static string Poly(RPoly p) => p.IsZero ? "0" : string.Join(",", p.Coefficients.Select(c => c.ToString()));

    private static RPoly ParsePoly(string s) => new(s.Split(',').Select(ParseRational).ToList());

    private static Rational ParseRational(string token)
    {
        token = token.Trim();
        var slash = token.IndexOf('/');
        if (!BigInteger.TryParse(slash < 0 ? token : token[..slash], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var n))
            throw new FormatException($"Not an exact rational: {token}");
        if (slash < 0) return new(n, BigInteger.One);
        if (!BigInteger.TryParse(token[(slash + 1)..], NumberStyles.None, CultureInfo.InvariantCulture, out var d) || d.IsZero)
            throw new FormatException($"Not an exact rational: {token}");
        return new(n, d);
    }
}
