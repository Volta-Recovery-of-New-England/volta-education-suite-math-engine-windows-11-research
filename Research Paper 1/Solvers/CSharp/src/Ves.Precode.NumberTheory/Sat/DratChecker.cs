namespace VoltaMathEngine.NumberTheory.Sat;

/// <summary>Verdict of the independent DRAT checker.</summary>
public sealed record DratVerdict(bool Valid, int LemmasChecked, int RatLemmas, string Detail);

/// <summary>
/// Independent forward DRAT checker. It shares no code or state with <see cref="CdclSolver"/>: it parses the formula and
/// the proof text itself and propagates by plain clause scanning, with no watched literals. Each added lemma must be RUP
/// (unit propagation on the current database plus the negated lemma reaches a conflict) or RAT on its first literal.
/// Deletions ("d ...") remove one matching clause. The proof is valid for UNSAT only if the empty clause is derived.
/// </summary>
public static class DratChecker
{
    private static List<int[]> ParseClauses(string text, bool allowDeletions, List<bool> deletionFlags)
    {
        var clauses = new List<int[]>();
        var current = new List<int>();
        bool deleting = false;
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.Trim();
            if (line.Length == 0 || line[0] == 'c' || line[0] == 'p')
            {
                continue;
            }

            foreach (string tok in line.Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                if (tok == "d" && allowDeletions && current.Count == 0)
                {
                    deleting = true;
                    continue;
                }

                int lit = int.Parse(tok, System.Globalization.CultureInfo.InvariantCulture);
                if (lit == 0)
                {
                    clauses.Add(current.ToArray());
                    deletionFlags.Add(deleting);
                    current.Clear();
                    deleting = false;
                }
                else
                {
                    current.Add(lit);
                }
            }
        }

        return clauses;
    }

    /// <summary>Unit propagation by scanning; returns true if a conflict is reached under the given assumptions.</summary>
    private static bool PropagatesToConflict(List<int[]> db, IEnumerable<int> assumptions)
    {
        var assigned = new Dictionary<int, bool>();   // variable -> value
        foreach (int a in assumptions)
        {
            int v = Math.Abs(a);
            bool val = a > 0;
            if (assigned.TryGetValue(v, out bool existing))
            {
                if (existing != val)
                {
                    return true;
                }
            }
            else
            {
                assigned[v] = val;
            }
        }

        bool changed = true;
        while (changed)
        {
            changed = false;
            foreach (int[] c in db)
            {
                int unassigned = 0, last = 0;
                bool satisfied = false;
                foreach (int l in c)
                {
                    if (assigned.TryGetValue(Math.Abs(l), out bool val))
                    {
                        if (val == (l > 0))
                        {
                            satisfied = true;
                            break;
                        }
                    }
                    else
                    {
                        unassigned++;
                        last = l;
                    }
                }

                if (satisfied)
                {
                    continue;
                }

                if (unassigned == 0)
                {
                    return true;
                }

                if (unassigned == 1)
                {
                    assigned[Math.Abs(last)] = last > 0;
                    changed = true;
                }
            }
        }

        return false;
    }

    private static bool IsRup(List<int[]> db, int[] lemma) => PropagatesToConflict(db, lemma.Select(l => -l));

    private static bool IsRat(List<int[]> db, int[] lemma)
    {
        if (lemma.Length == 0)
        {
            return false;
        }

        int pivot = lemma[0];
        foreach (int[] d in db)
        {
            if (!d.Contains(-pivot))
            {
                continue;
            }

            var resolvent = lemma.Concat(d.Where(l => l != -pivot)).Distinct().ToArray();
            if (resolvent.Any(l => resolvent.Contains(-l)))
            {
                continue;   // tautological resolvent is trivially implied
            }

            if (!IsRup(db, resolvent))
            {
                return false;
            }
        }

        return true;
    }

    /// <summary>Checks a DRAT proof of unsatisfiability for a DIMACS formula.</summary>
    public static DratVerdict Check(string dimacs, string proof)
    {
        ArgumentNullException.ThrowIfNull(dimacs);
        ArgumentNullException.ThrowIfNull(proof);
        var db = ParseClauses(dimacs, allowDeletions: false, new List<bool>());
        if (db.Any(c => c.Length == 0))
        {
            return new DratVerdict(true, 0, 0, "formula contains the empty clause");
        }

        var flags = new List<bool>();
        var steps = ParseClauses(proof, allowDeletions: true, flags);
        int checkedCount = 0, rat = 0;
        for (int i = 0; i < steps.Count; i++)
        {
            int[] lemma = steps[i];
            if (flags[i])
            {
                int idx = db.FindIndex(c => c.Length == lemma.Length && !c.Except(lemma).Any());
                if (idx >= 0)
                {
                    db.RemoveAt(idx);
                }

                continue;
            }

            checkedCount++;
            if (!IsRup(db, lemma))
            {
                if (!IsRat(db, lemma))
                {
                    return new DratVerdict(false, checkedCount, rat, $"lemma {checkedCount} [{string.Join(' ', lemma)}] is neither RUP nor RAT");
                }

                rat++;
            }

            if (lemma.Length == 0)
            {
                return new DratVerdict(true, checkedCount, rat, "empty clause derived");
            }

            db.Add(lemma);
        }

        return new DratVerdict(false, checkedCount, rat, "proof ends without the empty clause");
    }
}
