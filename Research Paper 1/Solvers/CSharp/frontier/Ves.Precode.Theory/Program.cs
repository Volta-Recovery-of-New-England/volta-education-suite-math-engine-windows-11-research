using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Theory;

// Usage: Ves.Precode.Theory FACE <rows.tsv> <out.tsv> [budget]
// rows.tsv: the merged R10.6 table (columns a, b, "Min ||psi||", "Lower bound", Delta). Output: one line per row with the
// dual breakpoint, interior factor, |J|, vertex criterion, and an independent exact recomputation of M.
CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
var sw = Stopwatch.StartNew();
if (args.Length >= 2 && args[0].ToUpperInvariant() == "SLICE2")
{
    // SLICE2 triple|file ...   env: R106S_MODE=lp|dual|check, R106S_TIMEOUT seconds
    PastenSlice2.Run(args.Skip(1).ToArray());
    return 0;
}

if (args.Length >= 3 && args[0].ToUpperInvariant() == "MINIMA")
{
    // MINIMA rows.tsv out.tsv rmax mmax budget
    int rmax = int.Parse(args[3], CultureInfo.InvariantCulture);
    long mmax = long.Parse(args[4], CultureInfo.InvariantCulture), bud = long.Parse(args[5], CultureInfo.InvariantCulture);
    var ls = File.ReadAllLines(args[1]);
    var hd = ls[0].Split('	');
    using var wo = new StreamWriter(args[2]);
    wo.WriteLine("a	b	r	M	Lstar_num	Lstar_den	status	lambda1	shortest_has_W	mu1	min_indep	nodes");
    foreach (var ln in ls.Skip(1))
    {
        var f = ln.Split('	');
        var a0 = BigInteger.Parse(f[Array.IndexOf(hd, "a")], CultureInfo.InvariantCulture);
        var b0 = BigInteger.Parse(f[Array.IndexOf(hd, "b")], CultureInfo.InvariantCulture);
        long m0 = long.Parse(f[Array.IndexOf(hd, "Min ||psi||")], CultureInfo.InvariantCulture);
        var fc = new PastenFace(a0, b0);
        if (fc.Side.Length > rmax || m0 > mmax)
        {
            continue;
        }

        wo.WriteLine(string.Join('	', a0, b0, fc.Side.Length, m0, fc.LStar.Numerator, fc.LStar.Denominator, Minima.Run(fc, m0, bud)));
        wo.Flush();
    }

    Console.WriteLine($"done {sw.Elapsed.TotalSeconds:F0} s");
    return 0;
}

if (args.Length >= 3 && args[0].ToUpperInvariant() == "MU")
{
    // MU rows.tsv out.tsv rmin rmax budgetPerRow radiusCap deadlineSeconds  (resource ceilings: per-row node budget,
    // enumeration radius cap, total wall-clock deadline; memory/threads are capped by the launcher's environment)
    int rlo = int.Parse(args[3], CultureInfo.InvariantCulture), rhi = int.Parse(args[4], CultureInfo.InvariantCulture);
    long bud = long.Parse(args[5], CultureInfo.InvariantCulture), rcap = long.Parse(args[6], CultureInfo.InvariantCulture);
    double deadline = double.Parse(args[7], CultureInfo.InvariantCulture);
    var ls = File.ReadAllLines(args[1]);
    var hd = ls[0].Split('\t');
    using var wo = new StreamWriter(args[2]);
    wo.WriteLine("a\tb\tr\tM\tLstar_num\tLstar_den\tstatus\tlambda_Lambda0\tsum\tnodes\tBprime_bound\tBprime_ok");
    foreach (var ln in ls.Skip(1))
    {
        if (sw.Elapsed.TotalSeconds > deadline)
        {
            wo.WriteLine("# deadline reached");
            break;
        }

        var f = ln.Split('\t');
        var a0 = BigInteger.Parse(f[Array.IndexOf(hd, "a")], CultureInfo.InvariantCulture);
        var b0 = BigInteger.Parse(f[Array.IndexOf(hd, "b")], CultureInfo.InvariantCulture);
        long m0 = long.Parse(f[Array.IndexOf(hd, "Min ||psi||")], CultureInfo.InvariantCulture);
        var fc = new PastenFace(a0, b0);
        int rr = fc.Side.Length;
        if (rr < rlo || rr > rhi)
        {
            continue;
        }

        string res = Mu.Run(fc, bud, rcap);
        var parts = res.Split('\t');
        string bnd = "", okc = "";
        if (parts[0] == "ok")
        {
            // B' : M <= L* + sum/2   <=>  2 M den <= 2 num + sum den
            var L = fc.LStar;
            BigInteger s = BigInteger.Parse(parts[2], CultureInfo.InvariantCulture);
            var lhs = 2 * (BigInteger)m0 * L.Denominator;
            var rhs = (2 * L.Numerator) + (s * L.Denominator);
            bnd = ((double)rhs / (double)(2 * L.Denominator)).ToString("F3", CultureInfo.InvariantCulture);
            okc = lhs <= rhs ? "yes" : "VIOLATION";
        }

        wo.WriteLine(string.Join('\t', a0, b0, rr, m0, fc.LStar.Numerator, fc.LStar.Denominator, res, bnd, okc));
        wo.Flush();
    }

    Console.WriteLine($"done {sw.Elapsed.TotalSeconds:F0} s");
    return 0;
}

if (args.Length < 3 || args[0].ToUpperInvariant() != "FACE")
{
    Console.WriteLine("usage: FACE rows.tsv out.tsv [budget]");
    return 2;
}

long budget = args.Length > 3 ? long.Parse(args[3], CultureInfo.InvariantCulture) : 2_000_000;
var lines = File.ReadAllLines(args[1]);
var head = lines[0].Split('\t');
int Col(string name) => Array.IndexOf(head, name);
int ca = Col("a"), cb = Col("b"), cm = Col("Min ||psi||"), cl = Col("Lower bound"), cd = Col("Delta");
using var fo = new StreamWriter(args[2]);
fo.WriteLine(string.Join('\t', "a", "b", "c", "r", "M", "Delta_ok", "LB_ok", "Lstar_num", "Lstar_den", "ceilL", "tstar",
    "ties", "interior", "J_size", "interior_omega", "Lstar_integer", "vertex_feasible", "criterion_consistent",
    "exact_M", "exact_k", "exact_verified", "exact_note", "work"));
int bad = 0;
foreach (var line in lines.Skip(1))
{
    var f = line.Split('\t');
    var a = BigInteger.Parse(f[ca], CultureInfo.InvariantCulture);
    var b = BigInteger.Parse(f[cb], CultureInfo.InvariantCulture);
    long m = long.Parse(f[cm], CultureInfo.InvariantCulture);
    var face = new PastenFace(a, b);
    // some table cells hold Delta as a float (e.g. 3.94e+16); compare those to 12 significant digits
    bool deltaOk = BigInteger.TryParse(f[cd], NumberStyles.None, CultureInfo.InvariantCulture, out var dt)
        ? dt == face.Delta
        : Math.Abs((double.Parse(f[cd], CultureInfo.InvariantCulture) / (double)face.Delta) - 1) < 1e-12;
    var ceil = PastenFace.Ceil(face.LStar);
    bool lbOk = BigInteger.Parse(f[cl], CultureInfo.InvariantCulture) == ceil && m >= ceil;
    char inter = face.Interior;
    int omega = Enumerable.Range(0, face.Side.Length).Count(i => face.Side[i] == inter);
    bool lint = face.LStar.IsInteger;
    long[]? vp = lint ? face.VertexPoint((long)face.LStar.Numerator) : null;
    bool vpOk = vp == null || face.Verify(vp, (long)face.LStar.Numerator, 1);
    // Theorem check: M == L*  <=>  the optimal face has an integer point at norm L* (all d_i = 0 in (*)).
    bool consistent = vpOk && ((vp != null) == (lint && m == (long)face.LStar.Numerator));
    var ex = face.ExactMinimum(m, budget, out string note);
    string exM = "", exK = "", exV = "";
    if (ex is { } e)
    {
        exM = e.N.ToString(CultureInfo.InvariantCulture);
        exK = e.K.ToString(CultureInfo.InvariantCulture);
        bool v = face.Verify(e.X, e.N, e.K);
        exV = v ? "yes" : "NO";
        if (!v || e.N != m)
        {
            bad++;
            note = "MISMATCH";
        }
    }

    if (!deltaOk || !lbOk || !consistent)
    {
        bad++;
    }

    fo.WriteLine(string.Join('\t', a, b, face.C, face.Side.Length, m, deltaOk, lbOk, face.LStar.Numerator,
        face.LStar.Denominator, ceil, face.TStar, face.Optimal.Length > 1, inter, face.J.Length, omega, lint, vp != null,
        consistent, exM, exK, exV, note, ex?.Work ?? 0));
    fo.Flush();
}

Console.WriteLine($"{lines.Length - 1} rows, {bad} inconsistencies, {sw.Elapsed.TotalSeconds:F0} s");
return bad == 0 ? 0 : 1;
