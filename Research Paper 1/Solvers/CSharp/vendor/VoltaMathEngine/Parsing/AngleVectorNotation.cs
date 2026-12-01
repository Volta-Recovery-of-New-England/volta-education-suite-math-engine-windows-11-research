namespace VoltaMathEngine.Parsing;

/// <summary>Reads a vector written between angle brackets, ⟨a, b, c⟩, as the vector(a, b, c) call the engine takes.</summary>
public static class AngleVectorNotation
{
    public static string Rewrite(string text)
        => text.Contains('⟨', StringComparison.Ordinal) || text.Contains('⟩', StringComparison.Ordinal)
            ? text.Replace("⟨", "vector(", StringComparison.Ordinal).Replace("⟩", ")", StringComparison.Ordinal)
            : text;
}
