using System.Text;

namespace VoltaMathEngine.NumberTheory.Sat;

/// <summary>Outcome of a SAT call.</summary>
public enum SatOutcome
{
    Satisfiable,
    Unsatisfiable,
    ResourceLimited,
}

/// <summary>
/// SAT result. For SAT the model (index v = value of variable v, 1-based) is returned; for UNSAT the DRAT proof (text,
/// one lemma per line, "d" lines for deletions, ending with the empty clause "0"), to be checked by the independent
/// <see cref="DratChecker"/> (Q.V8 export for R1.9 / R14.2).
/// </summary>
public sealed record SatResult(SatOutcome Outcome, bool[]? Model, string? DratProof, long Conflicts, long Decisions);

/// <summary>A CNF formula over variables 1..Variables; literals are nonzero ints (DIMACS convention).</summary>
public sealed record Cnf(int Variables, IReadOnlyList<int[]> Clauses)
{
    public static Cnf ParseDimacs(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        int vars = 0;
        var clauses = new List<int[]>();
        var current = new List<int>();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.Trim();
            if (line.Length == 0 || line[0] == 'c')
            {
                continue;
            }

            if (line[0] == 'p')
            {
                vars = int.Parse(line.Split(' ', StringSplitOptions.RemoveEmptyEntries)[2], System.Globalization.CultureInfo.InvariantCulture);
                continue;
            }

            foreach (string tok in line.Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                int lit = int.Parse(tok, System.Globalization.CultureInfo.InvariantCulture);
                if (lit == 0)
                {
                    clauses.Add(current.ToArray());
                    current.Clear();
                }
                else
                {
                    current.Add(lit);
                    vars = Math.Max(vars, Math.Abs(lit));
                }
            }
        }

        return new Cnf(vars, clauses);
    }

    public string ToDimacs()
    {
        var sb = new StringBuilder();
        sb.Append(System.Globalization.CultureInfo.InvariantCulture, $"p cnf {Variables} {Clauses.Count}\n");
        foreach (int[] c in Clauses)
        {
            sb.Append(string.Join(' ', c)).Append(" 0\n");
        }

        return sb.ToString();
    }

    /// <summary>True when the model satisfies every clause.</summary>
    public bool IsSatisfiedBy(bool[] model) => Clauses.All(c => c.Any(l => model[Math.Abs(l)] == (l > 0)));
}

/// <summary>
/// CDCL SAT solver: two watched literals, first-UIP conflict analysis with clause learning, VSIDS-style variable
/// activity with decay, phase saving and Luby restarts. Every learned clause is logged as a DRAT lemma (it is RUP with
/// respect to the clause database at the time it is learned); the final empty clause closes UNSAT proofs. Conflict
/// budgets give "resource-limited" outcomes, never a guess.
/// </summary>
public sealed class CdclSolver
{
    private readonly int _n;
    private readonly List<int[]> _clauses = new();
    private readonly List<int>[] _watches;      // index by literal code
    private readonly sbyte[] _value;           // per variable: 0 unassigned, 1 true, -1 false
    private readonly int[] _level;
    private readonly int[] _reason;            // clause index or -1
    private readonly bool[] _phase;
    private readonly double[] _activity;
    private readonly List<int> _trail = new();
    private readonly List<int> _trailLim = new();
    private readonly StringBuilder _proof = new();
    private double _inc = 1.0;
    private int _qhead;
    private bool _trivialUnsat;

    public CdclSolver(Cnf cnf)
    {
        ArgumentNullException.ThrowIfNull(cnf);
        _n = cnf.Variables;
        _watches = new List<int>[(2 * _n) + 2];
        for (int i = 0; i < _watches.Length; i++)
        {
            _watches[i] = new List<int>();
        }

        _value = new sbyte[_n + 1];
        _level = new int[_n + 1];
        _reason = Enumerable.Repeat(-1, _n + 1).ToArray();
        _phase = new bool[_n + 1];
        _activity = new double[_n + 1];
        foreach (int[] c in cnf.Clauses)
        {
            var lits = c.Distinct().ToArray();
            if (lits.Any(l => lits.Contains(-l)))
            {
                continue;   // tautology
            }

            if (lits.Length == 0)
            {
                _trivialUnsat = true;
                continue;
            }

            AddClause(lits, learned: false);
        }
    }

    private static int Code(int lit) => lit > 0 ? 2 * lit : (2 * -lit) + 1;

    private int LitValue(int lit)
    {
        int v = _value[Math.Abs(lit)];
        return lit > 0 ? v : -v;
    }

    private int DecisionLevel => _trailLim.Count;

    private int AddClause(int[] lits, bool learned)
    {
        int idx = _clauses.Count;
        _clauses.Add(lits);
        if (learned)
        {
            _proof.Append(string.Join(' ', lits)).Append(" 0\n");
        }

        if (lits.Length >= 2)
        {
            _watches[Code(-lits[0])].Add(idx);
            _watches[Code(-lits[1])].Add(idx);
        }

        return idx;
    }

    private void Assign(int lit, int reason)
    {
        int v = Math.Abs(lit);
        _value[v] = (sbyte)(lit > 0 ? 1 : -1);
        _level[v] = DecisionLevel;
        _reason[v] = reason;
        _trail.Add(lit);
    }

    /// <summary>Unit propagation; returns a conflicting clause index or -1.</summary>
    private int Propagate()
    {
        while (_qhead < _trail.Count)
        {
            int p = _trail[_qhead++];          // p became true, so clauses watching -p (code of p's falsified literal) are visited
            var ws = _watches[Code(p)];
            int i = 0, j = 0;
            while (i < ws.Count)
            {
                int ci = ws[i++];
                int[] c = _clauses[ci];
                int falseLit = -p;
                if (c[0] == falseLit)
                {
                    (c[0], c[1]) = (c[1], c[0]);
                }

                if (LitValue(c[0]) == 1)
                {
                    ws[j++] = ci;
                    continue;
                }

                bool found = false;
                for (int k = 2; k < c.Length; k++)
                {
                    if (LitValue(c[k]) != -1)
                    {
                        (c[1], c[k]) = (c[k], c[1]);
                        _watches[Code(-c[1])].Add(ci);
                        found = true;
                        break;
                    }
                }

                if (found)
                {
                    continue;
                }

                ws[j++] = ci;
                if (LitValue(c[0]) == -1)
                {
                    while (i < ws.Count)
                    {
                        ws[j++] = ws[i++];
                    }

                    ws.RemoveRange(j, ws.Count - j);
                    return ci;
                }

                Assign(c[0], ci);
            }

            ws.RemoveRange(j, ws.Count - j);
        }

        return -1;
    }

    private void Bump(int v)
    {
        _activity[v] += _inc;
        if (_activity[v] > 1e100)
        {
            for (int i = 1; i <= _n; i++)
            {
                _activity[i] *= 1e-100;
            }

            _inc *= 1e-100;
        }
    }

    private (int[] Learned, int BackLevel) Analyze(int conflict)
    {
        var seen = new bool[_n + 1];
        var learned = new List<int> { 0 };
        int counter = 0, p = 0, index = _trail.Count - 1;
        int ci = conflict;
        do
        {
            int[] c = _clauses[ci];
            for (int k = p == 0 ? 0 : 1; k < c.Length; k++)
            {
                int q = c[k];
                int v = Math.Abs(q);
                if (!seen[v] && _level[v] > 0)
                {
                    seen[v] = true;
                    Bump(v);
                    if (_level[v] >= DecisionLevel)
                    {
                        counter++;
                    }
                    else
                    {
                        learned.Add(q);
                    }
                }
            }

            while (!seen[Math.Abs(_trail[index])])
            {
                index--;
            }

            p = _trail[index];
            index--;
            ci = _reason[Math.Abs(p)];
            seen[Math.Abs(p)] = false;
            counter--;
            if (counter > 0 && ci >= 0)
            {
                // Invariant: the implied literal is the first literal of its reason (the k = 1 skip above relies on it).
                int[] rc = _clauses[ci];
                int pos = Array.IndexOf(rc, p);
                if (pos == 1)
                {
                    (rc[0], rc[1]) = (rc[1], rc[0]);   // both positions are watched, so the swap keeps the watch lists valid
                }
                else if (pos != 0)
                {
                    throw new InvalidOperationException("Reason-clause invariant violated (internal error).");
                }
            }
        }
        while (counter > 0);

        learned[0] = -p;
        int back = 0;
        if (learned.Count > 1)
        {
            int maxI = 1;
            for (int k = 2; k < learned.Count; k++)
            {
                if (_level[Math.Abs(learned[k])] > _level[Math.Abs(learned[maxI])])
                {
                    maxI = k;
                }
            }

            (learned[1], learned[maxI]) = (learned[maxI], learned[1]);
            back = _level[Math.Abs(learned[1])];
        }

        _inc /= 0.95;
        return (learned.ToArray(), back);
    }

    private void Backtrack(int level)
    {
        if (DecisionLevel <= level)
        {
            return;
        }

        int lim = _trailLim[level];
        for (int i = _trail.Count - 1; i >= lim; i--)
        {
            int v = Math.Abs(_trail[i]);
            _phase[v] = _value[v] > 0;
            _value[v] = 0;
            _reason[v] = -1;
        }

        _trail.RemoveRange(lim, _trail.Count - lim);
        _trailLim.RemoveRange(level, _trailLim.Count - level);
        _qhead = _trail.Count;
    }

    private int PickBranch()
    {
        int best = 0;
        double ba = -1;
        for (int v = 1; v <= _n; v++)
        {
            if (_value[v] == 0 && _activity[v] > ba)
            {
                ba = _activity[v];
                best = v;
            }
        }

        return best == 0 ? 0 : (_phase[best] ? best : -best);
    }

    private static long Luby(long i)
    {
        long size = 1, seq = 0;
        while (size < i + 1)
        {
            seq++;
            size = (2 * size) + 1;
        }

        long x = i;
        while (size - 1 != x)
        {
            size = (size - 1) >> 1;
            seq--;
            x %= size;
        }

        return 1L << (int)seq;
    }

    public SatResult Solve(long conflictBudget = 50_000_000)
    {
        long conflicts = 0, decisions = 0;
        if (_trivialUnsat)
        {
            _proof.Append("0\n");
            return new SatResult(SatOutcome.Unsatisfiable, null, _proof.ToString(), 0, 0);
        }

        // Top-level units.
        for (int ci = 0; ci < _clauses.Count; ci++)
        {
            int[] c = _clauses[ci];
            if (c.Length == 1)
            {
                int lv = LitValue(c[0]);
                if (lv == -1)
                {
                    _proof.Append("0\n");
                    return new SatResult(SatOutcome.Unsatisfiable, null, _proof.ToString(), 0, 0);
                }

                if (lv == 0)
                {
                    Assign(c[0], ci);
                }
            }
        }

        long restart = 0, nextRestart = 100 * Luby(0);
        long sinceRestart = 0;
        while (true)
        {
            int confl = Propagate();
            if (confl >= 0)
            {
                conflicts++;
                sinceRestart++;
                if (DecisionLevel == 0)
                {
                    _proof.Append("0\n");
                    return new SatResult(SatOutcome.Unsatisfiable, null, _proof.ToString(), conflicts, decisions);
                }

                var (learned, back) = Analyze(confl);
                Backtrack(back);
                int idx = AddClause(learned, learned: true);
                Assign(learned[0], learned.Length == 1 ? -1 : idx);
                if (conflicts >= conflictBudget)
                {
                    return new SatResult(SatOutcome.ResourceLimited, null, null, conflicts, decisions);
                }

                continue;
            }

            if (sinceRestart >= nextRestart)
            {
                restart++;
                nextRestart = 100 * Luby(restart);
                sinceRestart = 0;
                Backtrack(0);
                continue;
            }

            int lit = PickBranch();
            if (lit == 0)
            {
                var model = new bool[_n + 1];
                for (int v = 1; v <= _n; v++)
                {
                    model[v] = _value[v] > 0;
                }

                return new SatResult(SatOutcome.Satisfiable, model, null, conflicts, decisions);
            }

            decisions++;
            _trailLim.Add(_trail.Count);
            Assign(lit, -1);
        }
    }
}
