using System.Collections.Concurrent;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.NumberTheory.Research.R10;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.2-R10.4 frontier data: exhaustive trajectory classification beyond the OEIS range, antiderivative tables beyond
/// U-A's range, and bounded searches for arithmetic differential equations. Per-n results are exact (given certified
/// factorizations); statistics are "heuristic"; A(n) tables rest on the R10.3 bound (derived, reviewer-check required).
/// </summary>
internal static class DerivativeFrontier
{
    public static void Trajectories(string[] args)
    {
        int limit = args.Length > 0 ? int.Parse(args[0]) : 1_000_000;
        BigInteger cap = BigInteger.Pow(10, 40);
        Console.WriteLine($"R10.2 frontier: trajectory classification for 1 <= n <= {limit} (cap 10^40, 500 steps)");
        var cls = new TrajectoryClass[limit + 1];
        var steps = new int[limit + 1];
        var uncertified = new ConcurrentBag<int>();
        var cache = new ConcurrentDictionary<BigInteger, (TrajectoryClass Class, int Steps)>();
        Parallel.For(1, limit + 1, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, n =>
        {
            // Walk the trajectory; stop at a cached value, 0, a p^p-divisible value, a repeat, or the cap.
            var path = new List<BigInteger>();
            var seen = new HashSet<BigInteger>();
            BigInteger x = n;
            TrajectoryClass c = TrajectoryClass.Unknown;
            int tail = 0;
            bool cert = true;
            for (int k = 0; k <= 500; k++)
            {
                if (cache.TryGetValue(x, out var hit))
                {
                    c = hit.Class;
                    tail = hit.Steps;
                    break;
                }

                if (x.IsZero)
                {
                    c = TrajectoryClass.Zero;
                    break;
                }

                BigInteger? q = DerivativeDynamics.PrimePowerDivisor(x);
                if (q is not null)
                {
                    c = x == q.Value ? TrajectoryClass.Fixed : TrajectoryClass.PPGrow;
                    break;
                }

                if (!seen.Add(x))
                {
                    c = TrajectoryClass.Cycle;
                    break;
                }

                if (x > cap)
                {
                    break;
                }

                var d = ArithmeticDerivative.Derivative(x);
                if (!d.HasValue)
                {
                    break;
                }

                cert &= d.Conditions.Count == 0;
                path.Add(x);
                x = d.Value;
            }

            // Steps-to-zero for ZERO class: path length plus the cached tail.
            for (int i = 0; i < path.Count; i++)
            {
                int s = c == TrajectoryClass.Zero ? path.Count - i + tail : 0;
                cache.TryAdd(path[i], (c, s));
            }

            cls[n] = c;
            steps[n] = c == TrajectoryClass.Zero ? path.Count + tail : 0;
            if (!cert)
            {
                uncertified.Add(n);
            }
        });

        var counts = Enum.GetValues<TrajectoryClass>().ToDictionary(t => t, t => cls.Skip(1).Count(v => v == t));
        Console.WriteLine("class counts (exact): " + string.Join(", ", counts.Select(kv => $"{kv.Key} {kv.Value}")));
        Console.WriteLine($"uncertified factorizations along trajectories: {uncertified.Count}");
        int maxSteps = steps.Max();
        int argMax = Array.IndexOf(steps, maxSteps);
        Console.WriteLine($"longest trajectory to 0: n = {argMax}, {maxSteps} steps (exact)");
        var hist = steps.Skip(1).Where((s, i) => cls[i + 1] == TrajectoryClass.Zero).GroupBy(s => s).OrderBy(g => g.Key).Select(g => $"{g.Key}:{g.Count()}");
        Console.WriteLine("stopping-time histogram for ZERO class (steps:count): " + string.Join(" ", hist));
        foreach (int x in new[] { 10_000, 100_000, limit })
        {
            if (x <= limit)
            {
                Console.WriteLine($"density of ZERO class for n <= {x} (heuristic): {cls.Skip(1).Take(x).Count(v => v == TrajectoryClass.Zero) / (double)x:F5}");
            }
        }

        var unknownList = Enumerable.Range(1, limit).Where(n => cls[n] == TrajectoryClass.Unknown).Take(20).ToArray();
        Console.WriteLine($"UNKNOWN (candidates for open question (a), cap reached without 0 or p^p): {unknownList.Length} shown: [{string.Join(", ", unknownList)}]");
        Console.WriteLine($"cycles of length >= 2 among these trajectories: {counts[TrajectoryClass.Cycle]} (Ufnarovski-Ahlander Conjecture 3 predicts none; bounded evidence only)");
    }

    public static void Antiderivatives(string[] args)
    {
        int limit = args.Length > 0 ? int.Parse(args[0]) : 10_000;
        Console.WriteLine($"R10.3 frontier: A(n) = #{{x >= 2 : x' = n}} for 2 <= n <= {limit} by forward bucketing over x <= {(long)limit * limit / 4}");
        var table = R10.Antiderivatives.ForwardTable(limit);
        var sets = table.Value!;
        Console.WriteLine($"status {table.Status}; conditions: {string.Join("; ", table.Conditions)}");
        var dist = sets.GroupBy(s => s.Solutions.Count).OrderBy(g => g.Key).Select(g => $"A={g.Key}: {g.Count()} (first n = {g.Min(s => s.N)})");
        Console.WriteLine("distribution of A(n): " + string.Join("; ", dist));
        var evenZero = sets.Where(s => s.N % 2 == 0 && s.N >= 4 && s.Solutions.Count == 0).Select(s => s.N).ToArray();
        Console.WriteLine($"even n >= 4 with A(n) = 0: {evenZero.Length} (each would contradict Goldbach for n, since pq has derivative p + q) {string.Join(", ", evenZero.Take(10))}");
        var oddZero = sets.Where(s => s.N % 2 == 1 && s.Solutions.Count == 0).Select(s => s.N).ToArray();
        Console.WriteLine($"odd n with A(n) = 0: {oddZero.Length}; first 30: {string.Join(", ", oddZero.Take(30))}");
        Console.WriteLine($"proportion of odd n <= {limit} with A(n) = 0 (heuristic): {oddZero.Length / (double)sets.Count(s => s.N % 2 == 1):F4}");
        var max = sets.OrderByDescending(s => s.Solutions.Count).First();
        Console.WriteLine($"max A(n) = {max.Solutions.Count} at n = {max.N}");
        // Which k are attained, and the smallest n attaining each k up to 40.
        var firstK = new SortedDictionary<int, long>();
        foreach (var s in sets)
        {
            firstK.TryAdd(s.Solutions.Count, s.N);
        }

        Console.WriteLine("smallest n with A(n) = k: " + string.Join(", ", firstK.Where(kv => kv.Key <= 40).Select(kv => $"{kv.Key}->{kv.Value}")));
        int missing = Enumerable.Range(0, firstK.Keys.Max() + 1).Count(k => !firstK.ContainsKey(k));
        Console.WriteLine($"values k <= max A not attained in range: {missing}");
        // Spot-check against the independent inverse search.
        var rng = new Random(103);
        bool agree = true;
        for (int i = 0; i < 40; i++)
        {
            int n = rng.Next(2, limit + 1);
            agree &= R10.Antiderivatives.InverseSearch(n).Value!.Solutions.SequenceEqual(sets[n - 2].Solutions);
        }

        Console.WriteLine($"inverse DFS agrees with forward bucketing on 40 random n: {agree}");
    }

    public static void DifferentialEquations(string[] args)
    {
        int limit = args.Length > 0 ? int.Parse(args[0]) : 10_000_000;
        Console.WriteLine($"R10.4 frontier: bounded searches over 2 <= x <= {limit} (bounded-search complete)");
        long[] d = ArithmeticDerivative.Table(limit);
        for (int a = 1; a <= 4; a++)
        {
            var sol = new List<long>();
            for (long x = 2; x <= limit; x++)
            {
                if (d[x] == a * x)
                {
                    sol.Add(x);
                }
            }

            Console.WriteLine($"x' = {a} x: {sol.Count} solutions: [{string.Join(", ", sol.Take(25))}{(sol.Count > 25 ? ", ..." : string.Empty)}]");
        }

        Console.WriteLine("derived classification (reviewer-check required): over N, x' = a x iff x = prod (p^p)^{f_p} with sum f_p = a; checking each solution:");
        for (int a = 1; a <= 4; a++)
        {
            bool all = true;
            for (long x = 2; x <= limit; x++)
            {
                if (d[x] == a * x)
                {
                    var f = IntegerFactorizer.Factorize((ulong)x);
                    all &= f.All(pe => pe.Exponent % (int)pe.Prime == 0) && f.Sum(pe => pe.Exponent / (int)pe.Prime) == a;
                }
            }

            Console.WriteLine($"  a = {a}: every solution has the form: {all}");
        }

        var second = new List<long>();
        var secondEqFirst = new List<long>();
        for (long x = 2; x <= limit; x++)
        {
            long d1 = d[x];
            if (d1 < 0 || d1 > limit)
            {
                continue;
            }

            long d2 = d[d1];
            if (d2 == x)
            {
                second.Add(x);
            }

            if (d2 == d1 && d1 != 0)
            {
                secondEqFirst.Add(x);
            }
        }

        Console.WriteLine($"x'' = x (with x' <= {limit}): {second.Count} solutions: [{string.Join(", ", second.Take(30))}] (p^p are trivial; others would be 2-cycles of the derivative)");
        Console.WriteLine($"x'' = x' (x' a fixed point p^p): {secondEqFirst.Count} solutions: [{string.Join(", ", secondEqFirst.Take(40))}{(secondEqFirst.Count > 40 ? ", ..." : string.Empty)}]");
        var byTarget = secondEqFirst.GroupBy(x => d[x]).OrderBy(g => g.Key).Select(g => $"{g.Key}: {g.Count()}");
        Console.WriteLine("  grouped by x' (p^p): " + string.Join("; ", byTarget));
    }
}
