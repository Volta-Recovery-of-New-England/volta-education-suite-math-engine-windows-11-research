using System.Globalization;
using System.Text;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>Parses the canonical key of an exp-log expression back into the expression, so certificates can be read without the producing engine.</summary>
internal static class XlParser
{
    internal static bool TryParse(string text, out XL result, out string error)
    {
        result = XB.Zero;
        error = "";
        try
        {
            var pos = 0;
            result = Parse(text, ref pos);
            if (pos != text.Length) { error = "trailing text"; return false; }
            return true;
        }
        catch (FormatException ex) { error = ex.Message; return false; }
    }

    private static XL Parse(string s, ref int pos)
    {
        if (s[pos] == 'x') { pos++; return XB.X; }
        foreach (var head in new[] { "+(", "*(", "exp(", "log(", "^(" })
        {
            if (string.CompareOrdinal(s, pos, head, 0, head.Length) != 0) continue;
            pos += head.Length;
            var args = new List<XL>();
            var constantExponent = Rational.Zero;
            while (true)
            {
                if (head == "^(" && args.Count == 1) { constantExponent = ParseRational(s, ref pos); }
                else args.Add(Parse(s, ref pos));
                if (s[pos] == ',') { pos++; continue; }
                if (s[pos] == ')') { pos++; break; }
                throw new FormatException("expected , or )");
            }
            return head switch
            {
                "+(" => XB.Add(args),
                "*(" => XB.Mul(args),
                "exp(" => XB.Exp(args[0]),
                "log(" => XB.Log(args[0]),
                _ => XB.Pow(args[0], constantExponent),
            };
        }
        return XB.C(ParseRational(s, ref pos));
    }

    private static Rational ParseRational(string s, ref int pos)
    {
        var start = pos;
        while (pos < s.Length && (char.IsDigit(s[pos]) || s[pos] == '-' || s[pos] == '/')) pos++;
        var token = s[start..pos];
        if (token.Length == 0) throw new FormatException($"unexpected character at {start}");
        var parts = token.Split('/');
        if (parts.Length == 1) return new Rational(long.Parse(parts[0], CultureInfo.InvariantCulture), 1);
        return new Rational(long.Parse(parts[0], CultureInfo.InvariantCulture), long.Parse(parts[1], CultureInfo.InvariantCulture));
    }
}

/// <summary>The canonical text of a limit certificate: the expression, the claimed outcome, its status, and the decision record.</summary>
internal sealed record LimitCertificate(string Expression, LimitValueKind Kind, string? Value, AmpStatus Status, IReadOnlyList<string> Decisions);

internal static class LimitCertificateFormat
{
    internal const string Format = "amp.limit.explog";
    internal const int Version = 1;

    internal static LimitCertificate? From(XL expression, LimitResult result) =>
        result.Status is LimitStatus.Proven or LimitStatus.Conditional && result.Kind != LimitValueKind.None
            ? new(expression.Key, result.Kind, result.Value?.Key, result.Evidence, result.Decisions)
            : null;

    internal static string Write(LimitCertificate c)
    {
        var sb = new StringBuilder();
        sb.Append("format: ").Append(Format).Append('\n');
        sb.Append("version: ").Append(Version.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("producer: AMP1.1\n");
        sb.Append("direction: +infinity\n");
        sb.Append("expression: ").Append(c.Expression).Append('\n');
        sb.Append("kind: ").Append(c.Kind).Append('\n');
        if (c.Value is not null) sb.Append("value: ").Append(c.Value).Append('\n');
        sb.Append("status: ").Append(c.Status).Append('\n');
        foreach (var d in c.Decisions) sb.Append("decision: ").Append(d.Trim()).Append('\n');
        return sb.ToString();
    }

    internal static bool TryRead(string text, out LimitCertificate certificate, out string error)
    {
        certificate = null!;
        error = "";
        var fields = new Dictionary<string, string>();
        var decisions = new List<string>();
        foreach (var raw in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            var i = raw.IndexOf(": ", StringComparison.Ordinal);
            if (i < 0) { error = "malformed line"; return false; }
            var key = raw[..i];
            var value = raw[(i + 2)..];
            if (key == "decision") decisions.Add(value); else fields[key] = value;
        }
        if (!fields.TryGetValue("format", out var f) || f != Format) { error = "wrong format"; return false; }
        if (!fields.TryGetValue("version", out var v) || v != Version.ToString(CultureInfo.InvariantCulture)) { error = "wrong version"; return false; }
        if (!fields.TryGetValue("direction", out var d) || d != "+infinity") { error = "wrong direction"; return false; }
        if (!fields.TryGetValue("expression", out var expression) || !fields.TryGetValue("kind", out var kind) || !fields.TryGetValue("status", out var status)) { error = "missing field"; return false; }
        if (!Enum.TryParse<LimitValueKind>(kind, out var k) || !Enum.TryParse<AmpStatus>(status, out var s)) { error = "unknown kind or status"; return false; }
        certificate = new(expression, k, fields.GetValueOrDefault("value"), s, decisions);
        return true;
    }
}

/// <summary>
/// Independent check of a limit certificate. It shares no code with the Gruntz engine: it parses the expression and evaluates it in floating point at increasing x,
/// then tests the claimed outcome against the observed trend. Agreement is evidence of consistency (never proof), so a replayed claim keeps its status only when
/// the observed trend can actually contradict it.
/// </summary>
internal static class LimitCertificateVerifier
{
    private static readonly double[] Points = [30, 40, 60, 80, 120, 160, 240];

    internal static VerificationResult Verify(LimitCertificate c)
    {
        if (!XlParser.TryParse(c.Expression, out var expression, out var error)) return new(VerificationVerdict.Invalid, "expression does not parse: " + error);
        var samples = new List<(double X, double Y)>();
        foreach (var x in Points)
        {
            var y = Evaluate(expression, x);
            if (double.IsFinite(y)) samples.Add((x, y));
        }
        if (samples.Count < 3) return new(VerificationVerdict.VerificationResourceLimited, "too few finite evaluations to compare against the claim");
        switch (c.Kind)
        {
            case LimitValueKind.PositiveInfinity:
                return Increasing(samples, 1) ? new(VerificationVerdict.Valid, "values grow without bound") : new(VerificationVerdict.Invalid, "values do not grow to +infinity");
            case LimitValueKind.NegativeInfinity:
                return Increasing(samples, -1) ? new(VerificationVerdict.Valid, "values decrease without bound") : new(VerificationVerdict.Invalid, "values do not fall to -infinity");
            case LimitValueKind.Finite:
            {
                if (c.Value is null || !XlParser.TryParse(c.Value, out var value, out var e2)) return new(VerificationVerdict.Invalid, "value does not parse");
                var target = Evaluate(value, 1);
                if (!double.IsFinite(target)) return new(VerificationVerdict.VerificationResourceLimited, "claimed value is not evaluable");
                var errors = samples.Select(s => Math.Abs(s.Y - target)).ToList();
                var shrinking = errors.Zip(errors.Skip(1), (a, b) => b <= a * (1 + 1e-9) + 1e-12).All(t => t);
                var closer = errors[^1] < errors[0] * 0.9 || errors[^1] < 1e-6;
                return shrinking && closer ? new(VerificationVerdict.Valid, "values approach the claimed constant") : new(VerificationVerdict.Invalid, $"values do not approach {target}");
            }
        }
        return new(VerificationVerdict.Invalid, "certificate has no outcome");
    }

    private static bool Increasing(List<(double X, double Y)> s, int sign)
    {
        var scaled = s.Select(p => p.Y * sign).ToList();
        return scaled.Zip(scaled.Skip(1), (a, b) => b > a).All(t => t) && scaled[^1] > 1;
    }

    private static double Evaluate(XL e, double x) => e switch
    {
        XConst k => k.Value.ToDouble(),
        XVar => x,
        XAdd a => a.Terms.Sum(t => Evaluate(t, x)),
        XMul m => m.Factors.Aggregate(1.0, (acc, f) => acc * Evaluate(f, x)),
        XPow p => Math.Pow(Evaluate(p.Base, x), p.Exponent.ToDouble()),
        XExp u => Math.Exp(Evaluate(u.Arg, x)),
        XLog l => Math.Log(Evaluate(l.Arg, x)),
        _ => double.NaN,
    };
}

/// <summary>Independent replay of a creative-telescoping certificate: the identity Σ a_j(n)F(n+j,k) = G(n,k+1) − G(n,k) is checked in exact arithmetic on a grid of integer points.</summary>
internal static class TelescopingCertificateVerifier
{
    internal static VerificationResult Verify(HypTerm f, SumRecurrence r, int maxN = 14)
    {
        var order = r.A.Count - 1;
        var checkedPoints = 0;
        Rational? G(long n, long k)
        {
            var value = f.Evaluate(n + r.ShiftN, k + r.ShiftK);
            if (value is null) return null;
            var numerator = Rational.Zero;
            foreach (var ((a, b), coefficient) in r.CertificateNumerator.Terms)
                numerator += coefficient * Power(n, a) * Power(k, b);
            var g = numerator * value.Value;
            foreach (var (form, exponent) in r.ExtraFactor ?? [])
            {
                var argument = form.A * n + form.B * k + form.C;
                if (argument == 0 && exponent < 0) return null;
                for (var i = 0; i < Math.Abs(exponent); i++) g = exponent > 0 ? g * new Rational(argument, 1) : g / new Rational(argument, 1);
            }
            return g;
        }
        for (long n = 0; n <= maxN; n++)
            for (long k = -3; k <= 4 * n + 6; k++)
            {
                var left = Rational.Zero;
                var defined = true;
                for (var j = 0; j <= order; j++)
                {
                    var term = f.Evaluate(n + j, k);
                    if (term is null) { defined = false; break; }
                    left += r.A[j].Evaluate(new Rational(n, 1)) * term.Value;
                }
                var g1 = G(n, k + 1);
                var g0 = G(n, k);
                if (!defined || g1 is null || g0 is null) continue;
                checkedPoints++;
                if (left != g1.Value - g0.Value) return new(VerificationVerdict.Invalid, $"identity fails at n={n}, k={k}");
            }
        if (checkedPoints < 20) return new(VerificationVerdict.VerificationResourceLimited, "too few defined grid points");
        return new(VerificationVerdict.Valid, $"identity holds at {checkedPoints} grid points");
    }

    private static Rational Power(long b, int e)
    {
        var r = Rational.One;
        for (var i = 0; i < e; i++) r *= new Rational(b, 1);
        return r;
    }
}
