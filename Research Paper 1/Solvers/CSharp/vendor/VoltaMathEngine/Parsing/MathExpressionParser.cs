using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Parsing;

public sealed record ParseResult(ExpressionNode? Expression, string? Diagnostic, ExpressionMetadata? Metadata = null, bool IsRecovered = false)
{
    public bool IsSuccess => Expression is not null;
    public static ParseResult Success(ExpressionNode expression, ExpressionMetadata? metadata = null) => new(expression, null, metadata);
    public static ParseResult Failure(string diagnostic) => new(null, diagnostic);
}

public sealed class MathExpressionParser
{
    private readonly MathTokenizer _tokenizer = new();
    private readonly object _parseGate = new();
    private string _text = ""; private int _position;
    public ParseResult Parse(string text)
    {
        lock (_parseGate) return ParseCore(text);
    }
    private ParseResult ParseCore(string text)
    {
        if (string.IsNullOrWhiteSpace(text)) return ParseResult.Failure("An expression is required.");
        if (text.Length > MaxExpressionLength) return ParseResult.Failure("The expression is too long.");
        text = TextbookNotation.Rewrite(MatrixNotation.Rewrite(AngleVectorNotation.Rewrite(InputNormalizer.Normalize(text))));
        if (PrimeOdeNotation.Rewrite(text, out var primeDiagnostic) is not { } primeText) return ParseResult.Failure(primeDiagnostic!);
        try { text = CalculusNotation.Rewrite(IntegralNotation.Rewrite(primeText)); } catch (FormatException notationError) { return ParseResult.Failure(notationError.Message); }
        var tokens = _tokenizer.Tokenize(text); if (!tokens.IsSuccess) return ParseResult.Failure(tokens.Diagnostic!);
        _text = text; _position = 0; _depth = 0; _barDepth = 0;
        try { var expression = ParseExpression(); Skip(); if (_position != _text.Length) throw Error("Unexpected input."); if (WordMisuse(expression) is { } wordAdvice) return ParseResult.Failure(wordAdvice); return ParseResult.Success(expression, new ExpressionMetadata(text, 0, text.Length)); }
        catch (FormatException error) { return ParseResult.Failure(error.Message); }
    }
    private const int MaxNestingDepth = 200;
    private const int MaxExpressionLength = 4000;
    private int _depth;
    private int _barDepth;
    private ExpressionNode ParseExpression() => Nested(ParseExpressionCore);
    private ExpressionNode Nested(Func<ExpressionNode> parse)
    {
        if (++_depth > MaxNestingDepth) throw Error("The expression is nested too deeply.");
        try { return parse(); } finally { _depth--; }
    }
    private ExpressionNode ParseExpressionCore()
    {
        var left = ParseLogicalOr();
        Skip();
        return TakeSingle('=') ? new BinaryExpression("=", left, ParseLogicalOr()) : left;
    }
    private ExpressionNode ParseLogicalOr() { var left = ParseLogicalAnd(); while ((_barDepth == 0 && TakeString("||")) || TakeWord("or")) left = new BinaryExpression("or", left, ParseLogicalAnd()); return left; }
    private ExpressionNode ParseLogicalAnd() { var left = ParseEquationOperand(); while (TakeString("&&") || TakeWord("and")) left = new BinaryExpression("and", left, ParseEquationOperand()); return left; }
    /// <summary>A comparison, or an equation between two comparisons, so that equations can be joined with and and or to form a system.</summary>
    private ExpressionNode ParseEquationOperand()
    {
        var left = ParseComparison();
        Skip();
        return TakeSingle('=') ? new BinaryExpression("=", left, ParseComparison()) : left;
    }
    private ExpressionNode ParseComparison()
    {
        var first = ParseAdditive(); Skip();
        var operands = new List<ExpressionNode> { first }; var operators = new List<string>();
        while (TakeComparison() is { } op) { operators.Add(op); operands.Add(ParseAdditive()); Skip(); }
        if (operators.Count == 0) return first;
        if (operators.Count > 1 && operators.Any(static op => op is "==" or "!="))
            throw Error("Only <, <=, > and >= can be chained.");
        // a < x < b is a < x and x < b, each pair sharing the middle operand.
        ExpressionNode chain = new BinaryExpression(operators[0], operands[0], operands[1]);
        for (var index = 1; index < operators.Count; index++) chain = new BinaryExpression("and", chain, new BinaryExpression(operators[index], operands[index], operands[index + 1]));
        return chain;
    }
    private string? TakeComparison() { foreach (var (written, op) in ComparisonOperators) if (TakeString(written)) return op; return null; }
    private static readonly (string Written, string Operator)[] ComparisonOperators = [("==", "=="), ("!=", "!="), ("≠", "!="), ("<=", "<="), ("≤", "<="), (">=", ">="), ("≥", ">="), ("<", "<"), (">", ">")];
    private ExpressionNode ParseAdditive()
    {
        var left = ParseMultiplicative();
        while (true) { Skip(); if (Take('+')) left = new BinaryExpression("+", left, ParseMultiplicative()); else if (TakeAny("-−")) left = new BinaryExpression("-", left, ParseMultiplicative()); else return left; }
    }
    private ExpressionNode ParseMultiplicative()
    {
        var left = ParseUnary();
        while (true) { Skip(); if (TakeAny("*×·")) left = new BinaryExpression("*", left, ParseUnary()); else if (TakeAny("/÷")) left = new BinaryExpression("/", left, ParseUnary()); else if (Take('%')) left = new BinaryExpression("%", left, ParseUnary()); else if (StartsImplicitFactor()) left = new BinaryExpression("*", left, ParseUnary()); else return left; }
    }
    private ExpressionNode ParsePower()
    {
        var left = ParsePostfix(ParsePrimary()); Skip(); return Take('^') ? new BinaryExpression("^", left, ParseUnary()) : left;
    }
    private ExpressionNode ParseUnary() => Nested(ParseUnaryCore);
    private ExpressionNode ParseUnaryCore()
    {
        Skip(); if (Take('+')) return ParseUnary(); if (TakeAny("-−")) return new UnaryExpression("-", ParseUnary()); if (Take('!') || TakeWord("not")) return new UnaryExpression("!", ParseUnary()); return ParsePower();
    }
    /// <summary>Reads the superscript squares and cubes and the percent sign that follow a primary.</summary>
    private ExpressionNode ParsePostfix(ExpressionNode operand)
    {
        while (_position < _text.Length)
        {
            if (Take('²')) operand = new BinaryExpression("^", operand, LiteralExpression.Integer(2));
            else if (Take('³')) operand = new BinaryExpression("^", operand, LiteralExpression.Integer(3));
            else if (PeekChar() == '!' && (_position + 1 >= _text.Length || _text[_position + 1] != '=')) { Take('!'); operand = new FunctionExpression("factorial", [operand]); }
            else if (PeekChar() == '%' && !RemainderFollows()) { Take('%'); operand = new BinaryExpression("/", operand, LiteralExpression.Integer(100)); }
            else break;
        }
        return operand;
    }
    private char PeekChar() => _position < _text.Length ? _text[_position] : '\0';
    /// <summary>True when a percent sign has an operand after it that only a remainder can use: a number, or a name or bracket with spaces on both sides of the sign.</summary>
    private bool RemainderFollows()
    {
        var next = _position + 1;
        var spaced = _position > 0 && char.IsWhiteSpace(_text[_position - 1]) && next < _text.Length && char.IsWhiteSpace(_text[next]);
        while (next < _text.Length && char.IsWhiteSpace(_text[next])) next++;
        if (next >= _text.Length) return false;
        var c = _text[next];
        return char.IsDigit(c) || c == '.' || (spaced && (char.IsLetter(c) || c == '(' || c == '√'));
    }
    private ExpressionNode ParsePrimary()
    {
        Skip(); if (Take('(')) { var nested = ParseExpression(); Skip(); if (!Take(')')) throw Error("Missing closing parenthesis."); return nested; }
        if (Take('√')) { Skip(); return new FunctionExpression("sqrt", [TakeAny("-−") ? new UnaryExpression("-", ParsePrimary()) : ParsePrimary()]); }
        if (Take('|'))
        {
            _barDepth++;
            try { var inner = ParseExpression(); Skip(); if (!Take('|')) throw Error("Missing closing absolute value bar."); return new FunctionExpression("abs", [inner]); }
            finally { _barDepth--; }
        }
        if (_position < _text.Length && (char.IsDigit(_text[_position]) || _text[_position] == '.')) return ParseNumber();
        if (_einsumDepth > 0 && _position < _text.Length && _text[_position] == '"')
        {
            var close = _text.IndexOf('"', _position + 1);
            if (close < 0) throw Error("Missing closing quotation mark.");
            var literal = _text[(_position + 1)..close]; _position = close + 1; return LiteralExpression.Text(literal);
        }
        var identifier = ParseIdentifier();
        if (identifier.Equals("true", StringComparison.OrdinalIgnoreCase)) return LiteralExpression.Boolean(true);
        if (identifier.Equals("false", StringComparison.OrdinalIgnoreCase)) return LiteralExpression.Boolean(false);
        if (TrigPower(identifier) is { } trigPower) return trigPower;
        Skip(); if ((IsPlainVariable(identifier) || IsConstantName(identifier) || SelfApplied(identifier)) && _position < _text.Length && _text[_position] == '(' || !Take('(')) return identifier.Equals("pi", StringComparison.OrdinalIgnoreCase) || identifier == "π" ? new NamedConstantExpression("pi", Math.PI.ToString("R", CultureInfo.InvariantCulture)) : identifier == "e" ? new NamedConstantExpression("e", Math.E.ToString("R", CultureInfo.InvariantCulture)) : new SymbolExpression(identifier);
        if (identifier.Equals("extension", StringComparison.OrdinalIgnoreCase)) return ParseExtension();
        var isMatrix = identifier.Equals("matrix", StringComparison.OrdinalIgnoreCase);
        var isRow = identifier.Equals("row", StringComparison.OrdinalIgnoreCase);
        if (isRow && _matrixDepth == 0) throw Error("A row is only valid inside a matrix.");
        var arguments = new List<ExpressionNode>();
        Skip();
        if (Take(')')) throw Error("Function arguments cannot be empty.");
        if (isMatrix) _matrixDepth++;
        var isEinsum = identifier.Equals("einsum", StringComparison.OrdinalIgnoreCase);
        if (isEinsum) _einsumDepth++;
        try
        {
            arguments.Add(ParseExpression());
            Skip();
            while (Take(','))
            {
                Skip();
                if (_position < _text.Length && _text[_position] == ')') throw Error("Function arguments cannot be empty.");
                arguments.Add(ParseExpression());
                Skip();
            }
        }
        finally { if (isMatrix) _matrixDepth--; if (isEinsum) _einsumDepth--; }
        if (!Take(')')) throw Error("Missing closing parenthesis.");
        if (isMatrix) return BuildMatrix(arguments);
        if (identifier.Equals("summation", StringComparison.OrdinalIgnoreCase) || identifier.Equals("product", StringComparison.OrdinalIgnoreCase))
            return BuildBounded(identifier.ToLowerInvariant(), arguments);
        // Spoken-style names for the bounded forms. A single-argument sum is the statistics total and is left alone.
        if (arguments.Count == 4 && (identifier.Equals("sum", StringComparison.OrdinalIgnoreCase) || identifier.Equals("prod", StringComparison.OrdinalIgnoreCase)))
            return BuildBounded(identifier.Equals("sum", StringComparison.OrdinalIgnoreCase) ? "summation" : "product", arguments);
        if (identifier.Equals("solve", StringComparison.OrdinalIgnoreCase) && SolveAlias(arguments) is { } relation)
            return relation;
        if (identifier.Equals("integral", StringComparison.OrdinalIgnoreCase))
            return BuildBounded("integral", arguments);
        if (identifier.Equals("piecewise", StringComparison.OrdinalIgnoreCase))
        {
            if (arguments.Count < 2) throw Error("Piecewise requires at least one condition/value pair.");
            var hasOtherwise = arguments.Count % 2 == 1;
            var branchArgumentCount = hasOtherwise ? arguments.Count - 1 : arguments.Count;
            var branches = Enumerable.Range(0, branchArgumentCount / 2).Select(index => new PiecewiseExpression.Branch(arguments[index * 2], arguments[index * 2 + 1]));
            return new PiecewiseExpression(branches, hasOtherwise ? arguments[^1] : null);
        }
        return new FunctionExpression(identifier, arguments);
    }
    /// <summary>extension("family",version,"payload",child,...): the source form of a registered node family's node.</summary>
    private ExpressionNode ParseExtension()
    {
        var family = ParseQuoted();
        Skip(); if (!Take(',')) throw Error("An extension is written as extension(\"family\", version, \"payload\", child, ...).");
        Skip();
        var digitsStart = _position;
        while (_position < _text.Length && char.IsAsciiDigit(_text[_position])) _position++;
        if (_position == digitsStart || !int.TryParse(_text.AsSpan(digitsStart, _position - digitsStart), NumberStyles.None, CultureInfo.InvariantCulture, out var version) || version < 1)
            throw Error("An extension needs a schema version of 1 or more.");
        Skip(); if (!Take(',')) throw Error("An extension is written as extension(\"family\", version, \"payload\", child, ...).");
        var payload = ParseQuoted();
        var children = new List<ExpressionNode>();
        Skip();
        while (Take(',')) { children.Add(ParseExpression()); Skip(); }
        if (!Take(')')) throw Error("Missing closing parenthesis.");
        try { return new VoltaMathEngine.Substrate.ExtensionExpression(family, version, payload, children); }
        catch (ArgumentException error) { throw Error(error.Message); }
    }
    private string ParseQuoted()
    {
        Skip();
        if (!Take('"')) throw Error("Quoted text is expected.");
        var builder = new System.Text.StringBuilder();
        while (_position < _text.Length && _text[_position] != '"')
        {
            if (_text[_position] == '\\' && _position + 1 < _text.Length) _position++;
            builder.Append(_text[_position++]);
        }
        if (!Take('"')) throw Error("Quoted text is not closed.");
        return builder.ToString();
    }
    private int _matrixDepth;
    /// <summary>Greater than zero inside einsum(...), the only call whose first argument is a quoted subscript string.</summary>
    private int _einsumDepth;

    private ExpressionNode BuildMatrix(List<ExpressionNode> arguments)
    {
        var rows = new List<ImmutableArray<ExpressionNode>>();
        foreach (var argument in arguments)
        {
            if (argument is not FunctionExpression { Name: var name } row || !name.Equals("row", StringComparison.OrdinalIgnoreCase))
                throw Error("A matrix is written as matrix(row(...), row(...)).");
            if (row.Arguments.Any(static entry => entry.TraversePreOrder().Any(static node => node is FunctionExpression nested && nested.Name.Equals("row", StringComparison.OrdinalIgnoreCase))))
                throw Error("A matrix entry cannot contain a row.");
            rows.Add(row.Arguments);
        }
        var width = rows[0].Length;
        if (rows.Any(row => row.Length != width)) throw Error("Every matrix row must have the same number of entries.");
        if (rows.Count > MatrixExpression.MaxDimension || width > MatrixExpression.MaxDimension)
            throw Error($"A matrix can have at most {MatrixExpression.MaxDimension} rows and columns.");
        return new MatrixExpression(rows.Count, width, rows.SelectMany(static row => row));
    }

    /// <summary>
    /// solve(relation) and solve(relation, variable) read as the relation itself, which the solver then works. The variable must be the one
    /// the solver would pick anyway, so a request for a different variable is never silently answered for another one.
    /// </summary>
    private static ExpressionNode? SolveAlias(List<ExpressionNode> arguments)
    {
        if (arguments.Count is < 1 or > 2 || arguments[0] is not (BinaryExpression { Operator: "=" or "==" or "<" or "<=" or ">" or ">=" } or UnaryExpression { Operator: "!" or "not" })) return null;
        if (arguments.Count == 1) return arguments[0];
        if (arguments[1] is not SymbolExpression variable) return null;
        var symbols = Solving.SolverSupport.Symbols(arguments[0]).Distinct(StringComparer.Ordinal).OrderBy(static s => s, StringComparer.Ordinal).ToList();
        var chosen = symbols.Contains("x") ? "x" : symbols.FirstOrDefault();
        return symbols.Count == 1 && symbols[0] == variable.Name || chosen == variable.Name ? arguments[0] : null;
    }

    /// <summary>Reads term, variable, lower and upper arguments into a bounded binder.</summary>
    private ExpressionNode BuildBounded(string kind, List<ExpressionNode> arguments)
    {
        var allowsOpen = kind == "integral";
        if (arguments.Count != 4 && !(allowsOpen && arguments.Count == 2))
            throw Error(allowsOpen
                ? "integral requires a body and a variable, optionally followed by a lower and an upper limit."
                : $"{kind} requires a term, a variable, a lower limit and an upper limit.");
        if (arguments[1] is not SymbolExpression variable) throw Error($"The second argument of {kind} must be a variable name.");
        return arguments.Count == 2
            ? new BoundExpression(kind, variable.Name, arguments[0])
            : new BoundExpression(kind, variable.Name, arguments[0], arguments[2], arguments[3]);
    }

    private ExpressionNode ParseNumber()
    {
        var start = _position; while (_position < _text.Length && (char.IsDigit(_text[_position]) || _text[_position] == '.')) _position++;
        if (_position < _text.Length && (_text[_position] == 'e' || _text[_position] == 'E') && HasExponentDigits(_position + 1))
        {
            _position++;
            if (_text[_position] is '+' or '-') _position++;
            while (_position < _text.Length && char.IsDigit(_text[_position])) _position++;
        }
        var value = _text[start.._position];
        if (!value.Contains('.') && !value.Contains('e') && !value.Contains('E'))
            return BigInteger.TryParse(value, NumberStyles.None, CultureInfo.InvariantCulture, out var integer)
                ? LiteralExpression.Integer(integer)
                : throw Error("Numeric literal is invalid.");
        if (decimal.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out var number) && (number != 0 || !value.Any(static c => c is >= '1' and <= '9')))
            return LiteralExpression.Decimal(number);
        return ExactScientific(value) ?? throw Error("Numeric literal is invalid.");
    }
    /// <summary>1e999 and 1e-999 are past the range of a decimal, so they are built exactly as a whole number or a ratio of whole numbers rather than refused or rounded to zero.</summary>
    private static ExpressionNode? ExactScientific(string value)
    {
        var match = System.Text.RegularExpressions.Regex.Match(value, @"^(?<whole>\d*)(?:\.(?<fraction>\d*))?(?:[eE](?<exponent>[+-]?\d+))?$");
        if (!match.Success || !int.TryParse(match.Groups["exponent"].Value, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var exponent)) return null;
        var fraction = match.Groups["fraction"].Value;
        if (!BigInteger.TryParse(match.Groups["whole"].Value + fraction, NumberStyles.None, CultureInfo.InvariantCulture, out var digits)) return null;
        var scale = exponent - fraction.Length;
        if (Math.Abs(scale) > 5000) return null;
        return scale >= 0
            ? LiteralExpression.Integer(digits * BigInteger.Pow(10, scale))
            : new BinaryExpression("/", LiteralExpression.Integer(digits), LiteralExpression.Integer(BigInteger.Pow(10, -scale)));
    }
    private bool HasExponentDigits(int index)
    {
        if (index < _text.Length && _text[index] is '+' or '-') index++;
        return index < _text.Length && char.IsDigit(_text[index]);
    }
    /// <summary>The letters x, z, t and the usual constant names are variables (not function names like f, y or u), so x(x + 1) multiplies rather than calling a function named x.</summary>
    /// <summary>e, pi and i followed by a bracket multiply (e(2), pi(x + 1)) rather than calling a function of that name.</summary>
    private static bool IsConstantName(string identifier) => identifier == "e" || identifier.Equals("pi", StringComparison.OrdinalIgnoreCase) || identifier == "π" || identifier == "i";
    private static readonly HashSet<string> TrigNames = new(StringComparer.OrdinalIgnoreCase) { "sin", "cos", "tan", "sec", "csc", "cot", "sinh", "cosh", "tanh", "sech", "csch", "coth", "ln", "log" };
    /// <summary>sin^2(x) reads as sin(x)^2: a positive whole exponent written between a function name and its bracket.</summary>
    private ExpressionNode? TrigPower(string identifier)
    {
        if (!TrigNames.Contains(identifier)) return null;
        var saved = _position;
        Skip();
        if (!Take('^')) { _position = saved; return null; }
        Skip();
        var start = _position;
        while (_position < _text.Length && char.IsAsciiDigit(_text[_position])) _position++;
        if (start == _position || _position - start > 3 || !int.TryParse(_text.AsSpan(start, _position - start), NumberStyles.None, CultureInfo.InvariantCulture, out var exponent)) { _position = saved; return null; }
        Skip();
        if (!Take('(')) { _position = saved; return null; }
        _position--;
        var call = ParsePrimaryCall(identifier);
        return new BinaryExpression("^", call, LiteralExpression.Integer(exponent));
    }
    private ExpressionNode ParsePrimaryCall(string identifier)
    {
        Take('(');
        var arguments = new List<ExpressionNode> { ParseExpression() };
        Skip();
        while (Take(',')) { arguments.Add(ParseExpression()); Skip(); }
        if (!Take(')')) throw Error("Missing closing parenthesis.");
        return new FunctionExpression(identifier, arguments);
    }
    /// <summary>A single letter followed by a bracket that uses the same letter, as in y(y + 1) or u(u - 1), multiplies; y(0) and f(x) stay function calls.</summary>
    private bool SelfApplied(string identifier)
    {
        if (identifier.Length != 1 || !char.IsLetter(identifier[0]) || _position >= _text.Length || _text[_position] != '(') return false;
        var depth = 0;
        for (var cursor = _position; cursor < _text.Length; cursor++)
        {
            if (_text[cursor] == '(') depth++;
            else if (_text[cursor] == ')' && --depth == 0)
                return System.Text.RegularExpressions.Regex.IsMatch(_text[(_position + 1)..cursor], $@"(?<![\p{{L}}\p{{N}}_]){System.Text.RegularExpressions.Regex.Escape(identifier)}(?![\p{{L}}\p{{N}}_(])");
        }
        return false;
    }
    private static readonly Dictionary<string, string> WordSymbols = new(StringComparer.OrdinalIgnoreCase)
    {
        ["squared"] = "Write powers with ^, as in x^2.", ["cubed"] = "Write powers with ^, as in x^3.",
        ["derivative"] = "Write diff(x^2, x) or d/dx x^2.", ["differentiate"] = "Write diff(x^2, x) or d/dx x^2.",
        ["integrate"] = "Write integral(x^2, x) or ∫ x^2 dx.", ["factor"] = "Write factor(x^2 - 4), with the expression in brackets.",
        ["expand"] = "Write expand((x + 1)^2), with the expression in brackets.", ["simplify"] = "Write simplify(...), with the expression in brackets.",
        ["of"] = "Words are not read as math.", ["plus"] = "Use + for plus.", ["minus"] = "Use - for minus.", ["times"] = "Use * for times.",
        ["divided"] = "Use / for division.", ["equals"] = "Use = for equals.", ["over"] = "Use / for division."
    };
    /// <summary>English words typed into math would otherwise be multiplied as variables (x squared becomes x times squared), which is a silent misread.</summary>
    private static string? WordMisuse(ExpressionNode expression)
    {
        foreach (var node in expression.TraversePreOrder())
            if (node is SymbolExpression symbol && WordSymbols.TryGetValue(symbol.Name, out var advice))
                return $"'{symbol.Name}' is a word, not a variable. {advice}";
        return null;
    }
    private static bool IsPlainVariable(string identifier) => identifier.Length == 1 && "xztabckmnrs".Contains(identifier[0]);

    private string ParseIdentifier()
    {
        Skip(); var start = _position; while (_position < _text.Length && (char.IsLetterOrDigit(_text[_position]) || _text[_position] == '_')) _position++;
        if (start == _position) throw Error("Expected a number, symbol, function, or parenthesized expression.");
        if (!char.IsLetter(_text[start])) throw Error("An identifier must start with a letter.");
        // B_(t-1): a parenthesized subscript group belongs to the symbol, not to an implicit product.
        if (_text[_position - 1] == '_' && _position < _text.Length && _text[_position] == '(')
        {
            var close = _text.IndexOf(')', _position);
            var inner = close < 0 ? "" : _text[(_position + 1)..close];
            if (inner.Length > 0 && inner.All(static c => char.IsLetterOrDigit(c) || c is '+' or '-' or ' '))
            {
                var head = _text[start.._position];
                _position = close + 1;
                return head + inner.Replace(" ", "");
            }
        }
        return _text[start.._position];
    }
    private bool StartsImplicitFactor()
    {
        Skip();
        if (_position >= _text.Length) return false;
        // At bar depth 0 a lone '|' opens a new absolute value; inside bars it is the closer, and '||' stays logical or.
        if (_text[_position] == '|') return _barDepth == 0 && (_position + 1 >= _text.Length || _text[_position + 1] != '|');
        if (!(_text[_position] == '(' || _text[_position] == '√' || char.IsLetter(_text[_position]))) return false;
        var saved = _position;
        if (TakeWord("and") || TakeWord("or") || TakeWord("not")) { _position = saved; return false; }
        return true;
    }
    private bool TakeAny(string values) { if (_position < _text.Length && values.Contains(_text[_position])) { _position++; return true; } return false; }
    private bool Take(char value) { if (_position < _text.Length && _text[_position] == value) { _position++; return true; } return false; }
    private bool TakeSingle(char value) { if (_position < _text.Length && _text[_position] == value && (_position + 1 >= _text.Length || _text[_position + 1] != value)) { _position++; return true; } return false; }
    private bool TakeString(string value) { Skip(); if (_text.AsSpan(_position).StartsWith(value, StringComparison.Ordinal)) { _position += value.Length; return true; } return false; }
    private bool TakeWord(string value) { var saved = _position; Skip(); if (_text.AsSpan(_position).StartsWith(value, StringComparison.OrdinalIgnoreCase) && (_position + value.Length == _text.Length || !char.IsLetterOrDigit(_text[_position + value.Length]))) { _position += value.Length; return true; } _position = saved; return false; }
    private void Skip() { while (_position < _text.Length && char.IsWhiteSpace(_text[_position])) _position++; }
    private FormatException Error(string message) => new($"{message} At position {_position}.");
}
