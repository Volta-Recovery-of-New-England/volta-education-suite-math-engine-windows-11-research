using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.NumberTheory.Research.R13;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R13.3 frontier: records of f (A033833, "highly factorable numbers") and of H beyond the archived b-file
/// (last term 59281238016000 ~ 5.93e13). Status "partial": complete only conditional on the R13.3 non-increasing-exponent
/// lemma (derived, reviewer-check required).
/// </summary>
internal static class RecordFrontier
{
    public static void Run(string[] args)
    {
        int exp10 = args.Length > 0 ? int.Parse(args[0]) : 18;
        BigInteger limit = BigInteger.Pow(10, exp10);
        Console.WriteLine($"R13.3 frontier: records of f(n) and H(n) by signature search up to 10^{exp10}");
        var bfile = File.ReadLines(Path.Combine(FindRoot(), "src", "r", "oeis", "bfiles", "b033833.txt"))
            .Select(l => l.Trim()).Where(l => l.Length > 0 && l[0] != '#')
            .Select(l => BigInteger.Parse(l.Split(' ')[1], CultureInfo.InvariantCulture)).ToList();
        BigInteger bmax = bfile[^1];
        var cands = RecordSearch.CandidateSignatures(limit);
        Console.WriteLine($"candidate signatures: {cands.Count}; largest box volume {cands.Max(c => c.Signature.BoxVolume())}");
        var f = RecordSearch.BySignatureSearch(limit, FactorizationCountKind.Unordered);
        var recs = f.Value!;
        bool agree = recs.Where(r => r <= bmax).SequenceEqual(bfile);
        Console.WriteLine($"f records: {recs.Count} ({f.Status}; condition: {string.Join("; ", f.Conditions)}); agree with all {bfile.Count} b-file terms <= {bmax}: {agree}");
        var beyond = recs.Where(r => r > bmax).ToList();
        Console.WriteLine($"f records beyond the b-file ({beyond.Count}), with f(n) and log f / log n (heuristic):");
        foreach (BigInteger r in beyond)
        {
            var s = ExponentSignature.Of(r <= ulong.MaxValue ? (ulong)r : throw new OverflowException());
            BigInteger fv = FactorizationCounts.Unordered(s).Value;
            Console.WriteLine($"  {r} = {Describe(s)}: f = {fv}; log f / log n = {BigInteger.Log(fv) / BigInteger.Log(r):F5}");
        }

        var h = RecordSearch.BySignatureSearch(limit, FactorizationCountKind.Ordered);
        Console.WriteLine($"H records: {h.Value!.Count} ({h.Status}); last five:");
        double rho = OrderedFactorizationBound.Rho().Value;
        foreach (BigInteger r in h.Value.TakeLast(5))
        {
            var s = ExponentSignature.Of((ulong)r);
            BigInteger hv = FactorizationCounts.Ordered(s).Value;
            Console.WriteLine($"  {r} = {Describe(s)}: H = {hv}; H / n^rho = {Math.Exp(BigInteger.Log(hv) - (rho * BigInteger.Log(r))):E4} (heuristic; Klazar-Luca: H(n) < n^rho, cited-only)");
        }
    }

    private static string Describe(ExponentSignature s) => "signature " + s;

    private static string FindRoot()
    {
        var dir = new DirectoryInfo(AppContext.BaseDirectory);
        while (dir is not null && !Directory.Exists(Path.Combine(dir.FullName, "src", "r", "oeis")))
        {
            dir = dir.Parent;
        }

        return dir?.FullName ?? throw new DirectoryNotFoundException("group1-lab root not found");
    }
}
