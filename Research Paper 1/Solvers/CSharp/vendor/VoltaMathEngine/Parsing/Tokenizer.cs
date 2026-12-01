namespace VoltaMathEngine.Parsing;

public enum TokenKind { Number, Identifier, Plus, Minus, Star, Slash, Caret, Equals, Less, Greater, Bang, Ampersand, Pipe, Symbol, OpenParen, CloseParen, Comma, Text, End }
public sealed record SourceSpan(int Start, int Length);
public sealed record MathToken(TokenKind Kind, string Text, SourceSpan Span);
public sealed record TokenizationResult(IReadOnlyList<MathToken> Tokens, string? Diagnostic) { public bool IsSuccess => Diagnostic is null; }
public sealed class MathTokenizer
{
    private static bool HasExponentDigits(string text, int index)
    {
        if (index < text.Length && text[index] is '+' or '-') index++;
        return index < text.Length && char.IsDigit(text[index]);
    }
    public TokenizationResult Tokenize(string text)
    {
        var tokens = new List<MathToken>(); var index = 0;
        while (index < text.Length)
        {
            if (char.IsWhiteSpace(text[index])) { index++; continue; }
            var start = index; var c = text[index];
            if (char.IsDigit(c) || c == '.') { index++; while (index < text.Length && (char.IsDigit(text[index]) || text[index] == '.')) index++; if (index < text.Length && (text[index] == 'e' || text[index] == 'E') && HasExponentDigits(text, index + 1)) { index++; if (text[index] is '+' or '-') index++; while (index < text.Length && char.IsDigit(text[index])) index++; } tokens.Add(new(TokenKind.Number, text[start..index], new(start, index - start))); continue; }
            if (char.IsLetter(c) || c == '_') { index++; while (index < text.Length && (char.IsLetterOrDigit(text[index]) || text[index] == '_')) index++; tokens.Add(new(TokenKind.Identifier, text[start..index], new(start, index - start))); continue; }
            if (c == '"')
            {
                index++;
                while (index < text.Length && text[index] != '"') index += text[index] == '\\' && index + 1 < text.Length ? 2 : 1;
                if (index >= text.Length) return new([], $"A quoted text starting at position {start} is not closed.");
                index++;
                tokens.Add(new(TokenKind.Text, text[start..index], new(start, index - start))); continue;
            }
            var kind = c switch { '+' => TokenKind.Plus, '-' or '−' => TokenKind.Minus, '*' or '×' or '·' => TokenKind.Star, '/' or '÷' => TokenKind.Slash, '^' => TokenKind.Caret, '=' => TokenKind.Equals, '<' or '≤' => TokenKind.Less, '>' or '≥' => TokenKind.Greater, '!' or '≠' => TokenKind.Bang, '&' => TokenKind.Ampersand, '|' => TokenKind.Pipe, '√' or '²' or '³' or '%' => TokenKind.Symbol, '(' => TokenKind.OpenParen, ')' => TokenKind.CloseParen, ',' => TokenKind.Comma, _ => TokenKind.End };
            if (kind == TokenKind.End && c is '±' or '∓') return new([], $"'{c}' stands for two expressions at once, which one input cannot hold. Enter the + case and the − case separately.");
            if (kind == TokenKind.End) return new([], $"Unknown character '{c}' at position {index}.");
            tokens.Add(new(kind, c.ToString(), new(start, 1))); index++;
        }
        tokens.Add(new(TokenKind.End, "", new(text.Length, 0))); return new(tokens, null);
    }
}
