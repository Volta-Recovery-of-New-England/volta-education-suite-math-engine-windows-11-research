using System.Text;

namespace VoltaMathEngine.Parsing;

/// <summary>Reads a matrix written as rows in square brackets, [[0,-1],[1,0]], as the matrix(row(0,-1),row(1,0)) call the engine takes. Anything else in brackets is left as typed.</summary>
public static class MatrixNotation
{
    public static string Rewrite(string text)
    {
        if (!text.Contains('[', StringComparison.Ordinal)) return text;
        var builder = new StringBuilder(text.Length + 16);
        for (var index = 0; index < text.Length; index++)
        {
            if (text[index] == '[' && TryMatrix(text, index, out var rewritten, out var end))
            {
                builder.Append(rewritten);
                index = end;
                continue;
            }
            builder.Append(text[index]);
        }
        return builder.ToString();
    }

    private static bool TryMatrix(string text, int open, out string rewritten, out int close)
    {
        rewritten = ""; close = open;
        var matching = Match(text, open);
        if (matching < 0) return false;
        var inner = text[(open + 1)..matching];
        var rows = new List<string>();
        if (!inner.TrimStart().StartsWith('['))
        {
            // [1, 2; 3, 4]: semicolons separate the rows of a flat list, which is the form a matrix is displayed in.
            var flatRows = SplitTopLevel(inner, ';');
            if (flatRows.Count < 2 || flatRows.Any(static row => string.IsNullOrWhiteSpace(row))) return false;
            rewritten = "matrix(" + string.Join(",", flatRows.Select(row => "row(" + Rewrite(row.Trim()) + ")")) + ")";
            close = matching;
            return true;
        }
        foreach (var piece in SplitTopLevel(inner, ',', ';'))
        {
            var row = piece.Trim();
            if (row.Length < 2 || row[0] != '[' || Match(row, 0) != row.Length - 1) return false;
            rows.Add("row(" + Rewrite(row[1..^1]) + ")");
        }
        if (rows.Count == 0) return false;
        rewritten = "matrix(" + string.Join(",", rows) + ")";
        close = matching;
        return true;
    }

    private static int Match(string text, int open)
    {
        var depth = 0;
        for (var index = open; index < text.Length; index++)
        {
            if (text[index] is '[' or '(') depth++;
            else if (text[index] is ']' or ')' && --depth == 0) return text[index] == ']' ? index : -1;
        }
        return -1;
    }

    private static List<string> SplitTopLevel(string text, params char[] separators)
    {
        var pieces = new List<string>();
        var depth = 0;
        var start = 0;
        for (var index = 0; index < text.Length; index++)
        {
            if (text[index] is '[' or '(') depth++;
            else if (text[index] is ']' or ')') depth--;
            else if (depth == 0 && separators.Contains(text[index])) { pieces.Add(text[start..index]); start = index + 1; }
        }
        pieces.Add(text[start..]);
        return pieces;
    }
}
