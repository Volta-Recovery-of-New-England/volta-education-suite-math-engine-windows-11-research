using System.Numerics;
using System.Text;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R15;

/// <summary>How a witness for ||n|| splits n.</summary>
public enum ComplexitySplit : byte
{
    One,
    Sum,
    Product,
}

/// <summary>
/// R15.1: integer complexity ||n|| (Mahler-Popken; OEIS A005245): the least number of 1s writing n with + and x.
/// Table for all n &lt;= N by the classical DP ||n|| = min(min_{a+b=n} ||a|| + ||b||, min_{ab=n} ||a|| + ||b||), in the
/// exact pruned form of the R15 finalization: additive candidates a &lt;= n/2 are restricted to ||a|| &lt; ub - 3 log3(n/2),
/// valid by the lower bound ||m|| &gt;= 3 log3 m. Values are "proven" (exact DP). He's O(N polylog N) batch and sublinear
/// single-target algorithms (SOSA 2024) are not transcribed in the spec and are not implemented here.
/// </summary>
public sealed class ComplexityTable
{
    private readonly int[] _complexity;
    private readonly ComplexitySplit[] _split;
    private readonly int[] _operand;

    private ComplexityTable(int[] complexity, ComplexitySplit[] split, int[] operand)
    {
        _complexity = complexity;
        _split = split;
        _operand = operand;
    }

    public int Limit => _complexity.Length - 1;

    /// <summary>||n|| for 1 &lt;= n &lt;= Limit.</summary>
    public int this[int n] => n >= 1 && n <= Limit ? _complexity[n] : throw new ArgumentOutOfRangeException(nameof(n));

    /// <summary>Exact pruned DP (finalization fixture A algorithm).</summary>
    public static ComplexityTable BuildPruned(int limit)
    {
        if (limit < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(limit));
        }

        double ln3 = Math.Log(3);
        var c = new int[limit + 1];
        var split = new ComplexitySplit[limit + 1];
        var operand = new int[limit + 1];
        var mul = new int[limit + 1];
        var mulArg = new int[limit + 1];
        Array.Fill(mul, int.MaxValue);
        var byLevel = new List<List<int>>();   // level -> increasing list of a &lt;= limit/2 with ||a|| = level
        c[1] = 1;
        split[1] = ComplexitySplit.One;
        AddToLevel(byLevel, 1, 1);
        for (int n = 2; n <= limit; n++)
        {
            int ub = mul[n];
            ComplexitySplit how = ComplexitySplit.Product;
            int arg = mulArg[n];
            if (1 + c[n - 1] < ub)
            {
                ub = 1 + c[n - 1];
                how = ComplexitySplit.Sum;
                arg = 1;
            }

            double slack = (3 * Math.Log(n / 2.0) / ln3) + 1e-9;
            double lim = ub - slack;   // need ||a|| < lim
            int half = n / 2;
            for (int lev = 1; lev < lim && lev < byLevel.Count; lev++)
            {
                foreach (int a in byLevel[lev])
                {
                    if (a > half)
                    {
                        break;
                    }

                    int v = lev + c[n - a];
                    if (v < ub)
                    {
                        ub = v;
                        how = ComplexitySplit.Sum;
                        arg = a;
                        lim = ub - slack;
                    }
                }
            }

            c[n] = ub;
            split[n] = how;
            operand[n] = arg;
            if (n <= limit / 2)
            {
                AddToLevel(byLevel, ub, n);
            }

            // Multiplicative pushes from pairs (d, n) with 2 <= d <= n: complete, since all d <= n are final now.
            int m = Math.Min(n, limit / n);
            for (int d = 2; d <= m; d++)
            {
                int target = n * d;
                int v = c[d] + ub;
                if (v < mul[target])
                {
                    mul[target] = v;
                    mulArg[target] = d;
                }
            }
        }

        return new ComplexityTable(c, split, operand);
    }

    private static void AddToLevel(List<List<int>> byLevel, int level, int n)
    {
        while (byLevel.Count <= level)
        {
            byLevel.Add(new List<int>());
        }

        byLevel[level].Add(n);
    }

    /// <summary>Plain O(N^2) classical DP (independent cross-check, R15.1 section 4(e)).</summary>
    public static ComplexityTable BuildPlain(int limit)
    {
        var c = new int[limit + 1];
        var split = new ComplexitySplit[limit + 1];
        var operand = new int[limit + 1];
        c[1] = 1;
        for (int n = 2; n <= limit; n++)
        {
            int best = int.MaxValue;
            for (int a = 1; a <= n / 2; a++)
            {
                if (c[a] + c[n - a] < best)
                {
                    best = c[a] + c[n - a];
                    split[n] = ComplexitySplit.Sum;
                    operand[n] = a;
                }
            }

            for (int d = 2; d * d <= n; d++)
            {
                if (n % d == 0 && c[d] + c[n / d] < best)
                {
                    best = c[d] + c[n / d];
                    split[n] = ComplexitySplit.Product;
                    operand[n] = d;
                }
            }

            c[n] = best;
        }

        return new ComplexityTable(c, split, operand);
    }

    /// <summary>Witness expression (R15.1 section 4(c)) as a string over 1, +, x and parentheses with exactly ||n|| ones.</summary>
    public string Witness(int n)
    {
        var sb = new StringBuilder();
        Write(n, sb, false);
        return sb.ToString();
    }

    private void Write(int n, StringBuilder sb, bool insideProduct)
    {
        switch (_split[n])
        {
            case ComplexitySplit.One:
                sb.Append('1');
                break;
            case ComplexitySplit.Sum:
                if (insideProduct)
                {
                    sb.Append('(');
                }

                Write(_operand[n], sb, false);
                sb.Append('+');
                Write(n - _operand[n], sb, false);
                if (insideProduct)
                {
                    sb.Append(')');
                }

                break;
            default:
                Write(_operand[n], sb, true);
                sb.Append('*');
                Write(n / _operand[n], sb, true);
                break;
        }
    }

    /// <summary>Evaluates a witness string (independent check that it denotes n).</summary>
    public static BigInteger EvaluateWitness(string expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        int pos = 0;
        BigInteger v = ParseSum(expression, ref pos);
        if (pos != expression.Length)
        {
            throw new FormatException("Trailing input in witness.");
        }

        return v;
    }

    private static BigInteger ParseSum(string s, ref int pos)
    {
        BigInteger v = ParseProduct(s, ref pos);
        while (pos < s.Length && s[pos] == '+')
        {
            pos++;
            v += ParseProduct(s, ref pos);
        }

        return v;
    }

    private static BigInteger ParseProduct(string s, ref int pos)
    {
        BigInteger v = ParseAtom(s, ref pos);
        while (pos < s.Length && s[pos] == '*')
        {
            pos++;
            v *= ParseAtom(s, ref pos);
        }

        return v;
    }

    private static BigInteger ParseAtom(string s, ref int pos)
    {
        if (s[pos] == '1')
        {
            pos++;
            return BigInteger.One;
        }

        if (s[pos] != '(')
        {
            throw new FormatException("Unexpected character in witness.");
        }

        pos++;
        BigInteger v = ParseSum(s, ref pos);
        if (pos >= s.Length || s[pos] != ')')
        {
            throw new FormatException("Unbalanced parentheses in witness.");
        }

        pos++;
        return v;
    }

    /// <summary>Defect delta(n) = ||n|| - 3 log3 n as a double (display only; orderings use <see cref="CompareDefects"/>).</summary>
    public double Defect(int n) => this[n] - (3 * Math.Log(n) / Math.Log(3));

    /// <summary>
    /// Exact ordering of defects (R15.1 section 3, certified comparison with no floating point):
    /// delta(a) &lt; delta(b) iff 3^||a|| b^3 &lt; 3^||b|| a^3. Returns the sign of delta(a) - delta(b).
    /// </summary>
    public int CompareDefects(int a, int b) =>
        Math.Sign((BigInteger.Pow(3, this[a]) * BigInteger.Pow(b, 3)).CompareTo(BigInteger.Pow(3, this[b]) * BigInteger.Pow(a, 3)));

    /// <summary>Exact check of 3 log3 n &lt;= ||n|| &lt;= 3 log2 n, i.e. n^3 &lt;= 3^||n|| and 2^||n|| &lt;= n^3 (n &gt;= 2).</summary>
    public bool ClassicalBoundsHold(int n)
    {
        BigInteger n3 = BigInteger.Pow(n, 3);
        return n3 <= BigInteger.Pow(3, this[n]) && BigInteger.Pow(2, this[n]) <= n3;
    }
}
