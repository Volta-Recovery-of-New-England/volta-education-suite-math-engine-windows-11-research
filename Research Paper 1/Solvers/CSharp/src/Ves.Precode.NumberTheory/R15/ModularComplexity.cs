using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R15;

/// <summary>Operation sets for R15.5 complexity in Z/mZ.</summary>
public enum ModularOperations
{
    /// <summary>+ and x from 1 (Mahler-Popken operations).</summary>
    AddMultiply,

    /// <summary>+, - and x from 1 (subtraction variant, R15.5 section 4(c)).</summary>
    AddSubtractMultiply,
}

/// <summary>
/// R15.5 section 4(a): complexity of residues in Z/mZ by level-by-level closure. Level 1 = {1 mod m}; level k holds
/// the residues first reached by combining elements of levels i and k - i. Tables are "proven" per m (exact closure).
/// Kumar-Peng-Tran's definitions (inefficiency, resilience, modified complexity) are not transcribed and not implemented.
/// </summary>
public static class ModularComplexity
{
    /// <summary>Complexity of every residue (index r), or 0 for residues not reached by maxLevel.</summary>
    public static ResearchResult<int[]> Table(int modulus, ModularOperations operations = ModularOperations.AddMultiply, int maxLevel = 200)
    {
        if (modulus < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(modulus));
        }

        var best = new int[modulus];
        var levels = new List<List<int>> { new(), new() { 1 % modulus } };
        best[1 % modulus] = 1;
        int reached = 1;
        for (int k = 2; reached < modulus && k <= maxLevel; k++)
        {
            var fresh = new List<int>();
            for (int i = 1; i <= k / 2; i++)
            {
                foreach (int a in levels[i])
                {
                    foreach (int b in levels[k - i])
                    {
                        Consider((a + b) % modulus);
                        Consider((int)((long)a * b % modulus));
                        if (operations == ModularOperations.AddSubtractMultiply)
                        {
                            Consider(((a - b) % modulus + modulus) % modulus);
                            Consider(((b - a) % modulus + modulus) % modulus);
                        }
                    }
                }
            }

            levels.Add(fresh);

            void Consider(int v)
            {
                if (best[v] == 0)
                {
                    best[v] = k;
                    fresh.Add(v);
                    reached++;
                }
            }
        }

        var status = reached == modulus ? ResearchStatus.Proven : ResearchStatus.ResourceLimited;
        return new ResearchResult<int[]>(status == ResearchStatus.Proven ? best : null, status,
            $"level closure in Z/{modulus}Z ({operations})", Array.Empty<string>());
    }
}
