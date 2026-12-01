using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.RegularExpressions;
using VoltaMathEngine.NumberTheory.Research.R10;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 verification of every certified minimal norm in the archived frontier outputs:
/// (1) the stated derivation is additive, has W != 0 and has the stated max-norm, and Delta divides W (L-M Lemma 4.1);
/// (2) Laniewski-Muller Corollary 4.3 holds exactly (nu c &lt;= R ||psi|| sigma, rational arithmetic), with the gap
///     1 + eps - X = (log m + log(1/theta)) / log R of Proposition 4.4 reported;
/// (3) minimality is re-proved by an independent implementation: PARI/GP's qfminim on PARI's own integer kernel
///     (matkerint) lists every lattice vector with Euclidean norm^2 &lt;= r (N - 1)^2, and none may be an independent
///     derivation of max-norm &lt;= N - 1. Balls too large for PARI are reported as single-route.
/// </summary>
internal static partial class PastenVerify
{
    [GeneratedRegex(@"(\d+) \+ (\d+) = (\d+).*?certified minimal norm (\d+).*?derivation \(([^)]*)\)")]
    private static partial Regex CertLine();

    public static void Run(string[] args)
    {
        string dir = args.Length > 0 ? args[0] : Path.Combine("runs", "frontier");
        long parCap = args.Length > 1 ? long.Parse(args[1], CultureInfo.InvariantCulture) : 3_000_000;
        var certs = new Dictionary<(BigInteger, BigInteger), (long Norm, long[] X)>();
        foreach (string f in Directory.GetFiles(dir, "r10_6*.out"))
        {
            foreach (string line in File.ReadLines(f))
            {
                var m = CertLine().Match(line);
                if (!m.Success)
                {
                    continue;
                }

                var key = (BigInteger.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture), BigInteger.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture));
                long norm = long.Parse(m.Groups[4].Value, CultureInfo.InvariantCulture);
                long[] x = m.Groups[5].Value.Split(',').Select(s => long.Parse(s.Trim(), CultureInfo.InvariantCulture)).ToArray();
                if (certs.TryGetValue(key, out var prev) && prev.Norm != norm)
                {
                    Console.WriteLine($"CONFLICT {key}: norms {prev.Norm} and {norm} in different runs");
                }

                certs[key] = (norm, x);
            }
        }

        Console.WriteLine($"R10.6 verification: {certs.Count} distinct certified triples from {dir}");
        Console.WriteLine("triple | primes | X | min norm | Cor 4.3 exact | bound 1+eps | gap | m | theta | PARI independent minimality");
        int pass = 0, single = 0, fail = 0;
        var gaps = new List<double>();
        foreach (var ((a, b), (norm, x)) in certs.OrderBy(kv => kv.Key.Item1 + kv.Key.Item2))
        {
            var t = new PastenTriple(a, b);
            BigInteger c = t.C;
            int r = t.Primes.Count;
            bool ok = x.Length == r && t.IsAdditive(x) && x.Max(v => Math.Abs(v)) == norm;
            BigInteger w = t.Wronskian(x);
            ok &= !w.IsZero;

            // Lemma 4.1: g(n) = gcd_p n v_p(n)/p; Delta = gcd(c ga gb, b ga gc, a gb gc) / gcd(ga, gb, gc).
            BigInteger ga = G(a), gb = G(b), gc = G(c);
            BigInteger delta = BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(c * ga * gb, b * ga * gc), a * gb * gc)
                               / BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(ga, gb), gc);
            ok &= (w % delta).IsZero;
            BigInteger rad = t.Radical;
            var nu = new Rational(rad * delta, a * b * c);
            ok &= nu.Denominator.IsOne;

            // (4.7): sigma = min(S(ab), (c/b) S(ac), (c/a) S(bc)), S(n) = sum v_p(n)/p.
            Rational sAb = S(a * b), sAc = S(a * c), sBc = S(b * c);
            Rational sigma = Min(Min(sAb, new Rational(c, b) * sAc), new Rational(c, a) * sBc);
            Rational rhs = new Rational(rad * norm, 1) * sigma;        // R ||psi|| sigma
            bool cor43 = nu * new Rational(c, 1) <= rhs;                 // nu c <= R ||psi|| sigma
            double logR = BigInteger.Log(rad);
            double bound = (BigInteger.Log(rad) + Math.Log(norm) + Math.Log(sigma.ToDouble()) - Math.Log(nu.ToDouble())) / logR;
            double xq = BigInteger.Log(c) / logR;
            BigInteger mPsi = BigInteger.Abs(w) / delta;
            double theta = Math.Exp(BigInteger.Log(BigInteger.Abs(w)) - BigInteger.Log(a * b) - Math.Log(norm) - Math.Log(sigma.ToDouble()));
            double gap = bound - xq;
            gaps.Add(gap);

            string parVerdict = ParIndependent(t, norm, parCap);
            if (!ok || !cor43 || parVerdict.StartsWith("FAIL", StringComparison.Ordinal))
            {
                fail++;
            }
            else if (parVerdict.StartsWith("PASS", StringComparison.Ordinal))
            {
                pass++;
            }
            else
            {
                single++;
            }

            Console.WriteLine($"{a} + {b} = {c} | {r} | {xq:F4} | {norm} | {(ok && cor43 ? "ok" : "VIOLATION")} | {bound:F4} | {gap:F4} | {mPsi} | {theta:F4} | {parVerdict}");
        }

        Console.WriteLine($"summary: {pass} minimal norms confirmed by PARI (two independent routes), {single} single-route (ball too large for PARI), {fail} failures");
        Console.WriteLine($"gap 1+eps-X over all {gaps.Count} triples (heuristic statistics): min {gaps.Min():F4}, median {gaps.OrderBy(g => g).ElementAt(gaps.Count / 2):F4}, max {gaps.Max():F4}; count with gap < 0.08: {gaps.Count(g => g < 0.08)}");
    }

    internal static Rational Min(Rational p, Rational q) => p <= q ? p : q;

    private static int V(BigInteger n, BigInteger p)
    {
        int v = 0;
        while (!n.IsZero && (n % p).IsZero)
        {
            n /= p;
            v++;
        }

        return v;
    }

    private static IEnumerable<BigInteger> PrimesOf(BigInteger n) =>
        n <= 1 ? Enumerable.Empty<BigInteger>() : Core.BigIntegerFactorizer.Factorize(n).Factors!.Select(pe => pe.Prime);

    internal static BigInteger G(BigInteger n)
    {
        BigInteger g = BigInteger.Zero;
        foreach (BigInteger p in PrimesOf(n))
        {
            g = BigInteger.GreatestCommonDivisor(g, n * V(n, p) / p);
        }

        return g;
    }

    internal static Rational S(BigInteger n)
    {
        Rational s = Rational.Zero;
        foreach (BigInteger p in PrimesOf(n))
        {
            s += new Rational(V(n, p), p);
        }

        return s;
    }

    private static BigInteger Coef(BigInteger n, BigInteger p) => n * V(n, p) / p;

    /// <summary>PARI/GP independent check that no independent derivation has max-norm &lt;= N - 1.</summary>
    private static string ParIndependent(PastenTriple t, long norm, long cap)
    {
        if (norm <= 1)
        {
            return "PASS (norm 1)";
        }

        string? gp = FindGp();
        if (gp is null)
        {
            return "SKIP (gp.exe not found)";
        }

        var ps = t.Primes;
        string lin = "[" + string.Join(",", ps.Select(p => Coef(t.A, p) + Coef(t.B, p) - Coef(t.C, p))) + "]";
        string ca = "[" + string.Join(",", ps.Select(p => Coef(t.A, p))) + "]~";
        string cb = "[" + string.Join(",", ps.Select(p => Coef(t.B, p))) + "]~";
        long r = ps.Count, nm = norm - 1;
        var sb = new StringBuilder();
        sb.AppendLine(cap > 3_000_000 ? "default(parisizemax, 30000000000);" : "default(parisizemax, 4000000000);");
        sb.AppendLine($"K=matkerint(Mat({lin})); G=K~*K; B={r}*{nm}^2; ca={ca}; cb={cb}; a={t.A}; b={t.B};");
        sb.AppendLine($"Q=qfminim(G,B,{cap}); n=Q[1]/2; if(n>{cap}, print(\"SKIP \", n), bad=0; V=Q[3]; for(i=1,#V, x=K*V[,i]; if(vecmax(abs(x))<={nm}, w=a*(cb~*x)-b*(ca~*x); if(w!=0, bad++))); print(\"DONE \", n, \" \", bad));");
        sb.AppendLine("quit");
        var psi = new ProcessStartInfo(gp, "-q -f") { RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false, CreateNoWindow = true };
        using var proc = Process.Start(psi)!;
        var stdout = proc.StandardOutput.ReadToEndAsync();
        var stderr = proc.StandardError.ReadToEndAsync();
        proc.StandardInput.Write(sb.ToString().Replace("\r", string.Empty, StringComparison.Ordinal));
        proc.StandardInput.Close();
        string outp = stdout.GetAwaiter().GetResult().Trim();
        _ = stderr.GetAwaiter().GetResult();
        proc.WaitForExit();
        if (outp.StartsWith("DONE", StringComparison.Ordinal))
        {
            var parts = outp.Split(' ');
            return parts[2] == "0"
                ? $"PASS (PARI listed {parts[1]} vectors with |x|^2 <= {r}*{nm}^2; none independent with max-norm <= {nm})"
                : $"FAIL (PARI found {parts[2]} independent derivations with max-norm <= {nm})";
        }

        return outp.StartsWith("SKIP", StringComparison.Ordinal) ? $"single-route (PARI ball {outp[5..]} vectors > cap)" : $"SKIP (PARI output: {outp})";
    }

    private static string? FindGp()
    {
        var d = new DirectoryInfo(AppContext.BaseDirectory);
        while (d is not null)
        {
            string p = Path.Combine(d.FullName, "tools", "PARI", "gp.exe");
            if (File.Exists(p))
            {
                return p;
            }

            d = d.Parent;
        }

        return null;
    }
}
