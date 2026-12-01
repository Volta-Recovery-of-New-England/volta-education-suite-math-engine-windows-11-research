using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record ExpressionLayoutOptions(double Scale = 1, double CharacterWidth = 8, double LineHeight = 20)
{
    public ExpressionLayoutOptions Validate()
        => double.IsFinite(Scale) && double.IsFinite(CharacterWidth) && double.IsFinite(LineHeight) && Scale > 0 && CharacterWidth > 0 && LineHeight > 0
            ? this
            : throw new ArgumentOutOfRangeException(nameof(Scale), "Layout scale, character width and line height must be finite and positive.");
}

internal static class ExpressionSourceSpanMapper
{
    public static IReadOnlyDictionary<string, SourceSpan> Map(ExpressionNode expression, string source)
    {
        var spans = new Dictionary<string, SourceSpan>(StringComparer.Ordinal);
        var tokenization = new MathTokenizer().Tokenize(source);
        if (!tokenization.IsSuccess) return spans;
        var boundaries = tokenization.Tokens.Where(token => token.Kind != TokenKind.End)
            .SelectMany(token => new[] { token.Span.Start, token.Span.Start + token.Span.Length })
            .Append(0).Append(source.Length).Distinct().Order().ToArray();
        // Brackets opened minus brackets closed before each boundary. When the source is plain enough that no rewrite the parser
        // applies can add or drop a bracket, a substring whose brackets do not pair up cannot parse, so it is never tried.
        var openBefore = OpenBracketsBefore(tokenization.Tokens, boundaries);
        var bracketsDecide = BracketCountsDecide(source, tokenization.Tokens);
        var parser = new MathExpressionParser();
        // Every node searches the same substrings of its parent's span, so each substring is parsed once and its
        // canonical form (or failure, as null) reused; the parser is a pure function of the text.
        var parsedForms = new Dictionary<(int Start, int End), string?>();
        var rootSpan = new SourceSpan(0, source.Length);
        var rootMappedSpan = FindSpan(expression, rootSpan, rootSpan.Start);
        if (rootMappedSpan is not null) MapNode(expression, rootMappedSpan, "root");
        return spans;

        void MapNode(ExpressionNode node, SourceSpan containing, string path)
        {
            spans[path] = containing;
            var nextStart = containing.Start;
            for (var index = 0; index < node.Children.Length; index++)
            {
                var child = node.Children[index];
                var childSpan = FindSpan(child, containing, nextStart);
                if (childSpan is null) continue;
                MapNode(child, childSpan, $"{path}.{index}");
                nextStart = childSpan.Start + childSpan.Length;
            }
        }

        SourceSpan? FindSpan(ExpressionNode node, SourceSpan containing, int notBefore)
        {
            SourceSpan? best = null;
            var limit = containing.Start + containing.Length;
            var target = node.CanonicalForm;
            var first = Math.Max(containing.Start, notBefore);
            // Starts and ends ascend, so the first match found at each start is the shortest there, and a start only replaces the
            // best span with a strictly shorter one: the shortest span wins, and among equals the earliest.
            for (var startIndex = 0; startIndex < boundaries.Length && boundaries[startIndex] < limit; startIndex++)
            {
                var start = boundaries[startIndex];
                if (start < first) continue;
                for (var endIndex = startIndex + 1; endIndex < boundaries.Length; endIndex++)
                {
                    var end = boundaries[endIndex];
                    if (end > limit || best is not null && end - start >= best.Length) break;
                    if (bracketsDecide && openBefore[startIndex] != openBefore[endIndex]) continue;
                    if (ParsedForm(start, end) == target) { best = new(start, end - start); break; }
                }
            }
            return best;
        }

        string? ParsedForm(int start, int end)
        {
            if (parsedForms.TryGetValue((start, end), out var form)) return form;
            var parsed = parser.Parse(source[start..end]);
            form = parsed.IsSuccess ? parsed.Expression?.CanonicalForm : null;
            parsedForms[(start, end)] = form;
            return form;
        }
    }

    private static int[] OpenBracketsBefore(IReadOnlyList<MathToken> tokens, int[] boundaries)
    {
        var open = new int[boundaries.Length];
        var token = 0;
        var depth = 0;
        for (var index = 0; index < boundaries.Length; index++)
        {
            for (; token < tokens.Count && tokens[token].Span.Start + tokens[token].Span.Length <= boundaries[index]; token++)
            {
                if (tokens[token].Kind == TokenKind.OpenParen) depth++;
                else if (tokens[token].Kind == TokenKind.CloseParen) depth--;
            }
            open[index] = depth;
        }
        return open;
    }

    /// <summary>
    /// True when every rewrite the parser applies before reading keeps the number of opening and closing brackets equal, so that a
    /// text whose counts differ cannot parse: the reader itself pairs every bracket it takes. That holds for ASCII operators, digits
    /// and unaccented letters with the few symbols the normalizer leaves alone. Quoted text, primes, underscores, other brackets,
    /// other symbols and a written ^H (a conjugate transpose, which wraps its operand) are left to the full search.
    /// </summary>
    internal static bool BracketCountsDecide(string source, IReadOnlyList<MathToken> tokens)
    {
        foreach (var token in tokens)
            if (token.Kind is TokenKind.Text or TokenKind.Symbol && token.Text != "√") return false;
        foreach (var c in source)
        {
            if (c is '_' or '\'' or '"' or '\\' or '$' or '[' or ']' or '{' or '}' or ';') return false;
            if (c > 127 && c is not ('×' or '÷' or '−' or '·' or 'π' or '√' or '≤' or '≥' or '≠')) return false;
        }
        return !source.Contains("^H", StringComparison.Ordinal);
    }
}

/// <summary>
/// One run of text painted inside a layout box. Coordinates are absolute in the layout space. <see cref="Height"/> is the
/// line height the run was measured at (so a painter can derive font size), and <see cref="StretchY"/> is greater than one
/// for delimiters that must span a tall argument.
/// </summary>
public sealed record ExpressionTextRun(string Text, double X, double Y, double Height, double StretchY = 1);

public sealed record ExpressionLayoutBox(string Path, ExpressionNode Expression, double X, double Y, double Width, double Height, double Baseline, string Role = "content", SourceSpan? SourceSpan = null,
    IReadOnlyList<ExpressionTextRun>? Runs = null);
public enum ExpressionLayoutDecorationKind { FractionBar, RadicalVinculum, RadicalHookSegment }
public sealed record ExpressionLayoutDecoration(string Path, ExpressionLayoutDecorationKind Kind, double StartX, double StartY, double EndX, double EndY);
public sealed record ExpressionLayoutResult(IReadOnlyList<ExpressionLayoutBox> Boxes, double Width, double Height, double Baseline,
    IReadOnlyList<ExpressionLayoutDecoration> Decorations);

/// <summary>
/// Lays an expression out as two-dimensional mathematics: stacked fractions (including exact rational values),
/// raised exponents, subscripts, radicals, bracket pairs sized to their contents, and case lists. Every box maps to
/// one expression node, so selection and hit testing stay tied to the authored tree.
/// </summary>
public sealed class CanonicalExpressionLayoutEngine
{
    public ExpressionLayoutResult Layout(ExpressionNode expression, ExpressionLayoutOptions? options = null, string? source = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var settings = (options ?? new()).Validate();
        var layout = Measure(expression, settings, settings.Scale, false);
        var boxes = new List<ExpressionLayoutBox>();
        var decorations = new List<ExpressionLayoutDecoration>();
        Place(layout, 0, 0, "root", boxes, decorations);
        if (source is not null)
        {
            var sourceSpans = ExpressionSourceSpanMapper.Map(expression, source);
            for (var index = 0; index < boxes.Count; index++)
                boxes[index] = boxes[index] with { SourceSpan = sourceSpans.GetValueOrDefault(boxes[index].Path) };
        }
        return new(boxes, layout.Width, layout.Height, layout.Baseline, decorations);
    }

    private const double ExponentScale = .7;
    private const double SubscriptScale = .7;

    private static NodeLayout Measure(ExpressionNode expression, ExpressionLayoutOptions options, double scale, bool hideLeadingSign)
    {
        var cw = options.CharacterWidth * scale;
        var lh = options.LineHeight * scale;
        switch (expression)
        {
            case BinaryExpression { Operator: "/" } quotient:
                return Fraction(expression, Measure(quotient.Left, options, scale, false), Measure(quotient.Right, options, scale, false), cw, lh, scale);
            case BinaryExpression { Operator: "^" } power:
                return Power(power, options, scale, cw, lh);
            case BinaryExpression binary:
                return Infix(binary, options, scale, cw, lh);
            case UnaryExpression unary:
                return Prefix(unary, options, scale, cw, lh, hideLeadingSign);
            case FunctionExpression function:
                return Call(function, options, scale, cw, lh);
            case BoundExpression { BinderKind: "summation" or "product", Lower: not null, Upper: not null } series:
                return LargeOperator(series, options, scale, cw, lh);
            case BoundExpression { BinderKind: "integral" } integral:
                return Integral(integral, options, scale, cw, lh);
            case MatrixExpression matrix:
                return Grid(matrix, matrix.Rows, matrix.Columns, index => Measure(matrix.Children[index], options, scale, false), cw, lh, "[", "]");
            case BoundExpression bound:
            {
                var row = new Row(lh);
                row.Text($"{bound.BinderKind}_{bound.BinderName}", cw);
                row.Open(cw);
                row.Child(0, Measure(bound.Body, options, scale, false));
                row.Close(cw);
                return row.Finish(expression);
            }
            case CompositeExpression composite:
            {
                var row = new Row(lh);
                for (var index = 0; index < composite.Members.Length; index++)
                {
                    if (index > 0) row.Text(",", cw, cw * .5, cw * 1.5);
                    row.Child(index, Measure(composite.Members[index], options, scale, false));
                }
                if (composite.Members.Length == 0) row.Text(" ", cw);
                return row.Finish(expression);
            }
            case PiecewiseExpression piecewise:
                return Cases(piecewise, options, scale, cw, lh);
            case NumericValueExpression { Value.Kind: NumericKind.Rational } rational:
            {
                var value = rational.Value.RationalValue;
                var negative = value.Numerator.Sign < 0;
                var numerator = TextLeaf(null, System.Numerics.BigInteger.Abs(value.Numerator).ToString(System.Globalization.CultureInfo.InvariantCulture), cw, lh, 1);
                var denominator = TextLeaf(null, value.Denominator.ToString(System.Globalization.CultureInfo.InvariantCulture), cw, lh, 1);
                var fraction = Fraction(expression, numerator, denominator, cw, lh, scale, ownsChildren: false);
                if (!negative) return fraction;
                var row = new Row(lh);
                row.Text("−", cw, cw * .25, cw * 1.25);
                row.Embed(expression, fraction);
                return row.Finish(expression);
            }
            default:
                return Leaf(expression, cw, lh);
        }
    }

    // ---- leaves -------------------------------------------------------------------------------------------------

    private static NodeLayout Leaf(ExpressionNode expression, double cw, double lh)
    {
        switch (expression)
        {
            case SymbolExpression symbol:
                return SymbolLeaf(expression, symbol.Name, cw, lh);
            case NamedConstantExpression constant:
                return SymbolLeaf(expression, constant.Name, cw, lh);
            case LiteralExpression literal:
                return TextLeaf(expression, literal.Value, cw, lh, 1);
            case NumericValueExpression numeric:
                return TextLeaf(expression, ReadableMathFormatter.Format(numeric.Value), cw, lh, 1);
            default:
                return TextLeaf(expression, ReadableMathFormatter.Format(expression), cw, lh, 1);
        }
    }

    private static readonly IReadOnlyDictionary<string, string> Greek = new Dictionary<string, string>(StringComparer.Ordinal)
    {
        ["pi"] = "π", ["theta"] = "θ", ["alpha"] = "α", ["beta"] = "β", ["gamma"] = "γ", ["delta"] = "δ", ["lambda"] = "λ",
        ["mu"] = "μ", ["sigma"] = "σ", ["phi"] = "φ", ["omega"] = "ω", ["rho"] = "ρ", ["tau"] = "τ", ["infinity"] = "∞"
    };

    /// <summary>
    /// Where a name is written as a base with a subscript: B_(t-1) at the underscore, and a letter or Greek name followed by digits (C1, x2, theta0) at the first digit,
    /// the way the constants of a solution are printed. Null when the name is written whole.
    /// </summary>
    private static (string Base, string Subscript)? SplitSubscript(string name)
    {
        var underscore = name.IndexOf('_');
        if (underscore > 0 && underscore < name.Length - 1) return (name[..underscore], name[(underscore + 1)..]);
        var digits = name.Length;
        while (digits > 1 && char.IsAsciiDigit(name[digits - 1])) digits--;
        if (digits == name.Length || digits == 0) return null;
        var baseName = name[..digits];
        return baseName.Length == 1 && char.IsAsciiLetter(baseName[0]) || Greek.ContainsKey(baseName) ? (baseName, name[digits..]) : null;
    }

    private static NodeLayout SymbolLeaf(ExpressionNode expression, string name, double cw, double lh)
    {
        if (SplitSubscript(name) is not { } split)
            return TextLeaf(expression, Greek.GetValueOrDefault(name, name), cw, lh, 1);
        var (baseName, subscript) = split;
        var baseText = Greek.GetValueOrDefault(baseName, baseName);
        var baseWidth = TextWidth(baseText, cw);
        var subHeight = lh * SubscriptScale;
        var subY = lh * .4;
        var subWidth = TextWidth(subscript, cw) * SubscriptScale;
        return new(expression, baseWidth + subWidth, Math.Max(lh, subY + subHeight), lh * .75, [], [],
        [
            new(baseText, 0, 0, lh),
            new(subscript, baseWidth, subY, subHeight)
        ]);
    }

    private static NodeLayout TextLeaf(ExpressionNode? expression, string text, double cw, double lh, double widthFactor)
    {
        if (text.Length == 0) text = " ";
        // A hyphen is a third of an em wide, so a negative number drawn with one leaves a gap before whatever follows; the true minus fills its cell.
        else if (text.Length > 1 && text[0] == '-' && char.IsDigit(text[1])) text = "−" + text[1..];
        return new(expression, Math.Max(cw, TextWidth(text, cw) * widthFactor), lh, lh * .75, [], [], [new(text, 0, 0, lh)]);
    }

    private static int TextLength(string text) => text.EnumerateRunes().Count();

    // Advance widths of the Times New Roman capitals, in thousandths of an em. The layout counts every character as one
    // fixed cell, which is too narrow for letters like M and W and lets a name such as PMT run into what follows it.
    private static readonly int[] CapitalAdvances =
        [722, 667, 667, 722, 611, 556, 722, 722, 333, 389, 722, 611, 889, 722, 722, 556, 722, 667, 556, 611, 722, 722, 944, 722, 722, 611];

    // The lowercase advances, for the same reason: m and w are wider than the fixed cell, so a name or subscript such as m_w ran into the bracket after it.
    private static readonly int[] LowercaseAdvances =
        [444, 500, 444, 500, 444, 333, 500, 500, 278, 278, 500, 278, 778, 500, 500, 500, 500, 333, 389, 278, 500, 500, 722, 500, 500, 444];

    /// <summary>
    /// The width of a run of text in the same units as the character cell. A single character keeps at least its cell, so a lone i or l
    /// still has room around it; a longer run takes its measured width, since a name like factorial counted as nine full cells left a
    /// gap of more than an em before its bracket.
    /// </summary>
    private static double TextWidth(string text, double characterWidth)
    {
        var cells = TextLength(text) * characterWidth;
        var em = characterWidth / .55;
        var measured = text.Sum(c => c switch
        {
            >= 'A' and <= 'Z' => CapitalAdvances[c - 'A'] / 1000d * em,
            >= 'a' and <= 'z' => LowercaseAdvances[c - 'a'] / 1000d * em,
            _ => characterWidth
        });
        return TextLength(text) > 1 ? measured : Math.Max(cells, measured);
    }

    // ---- composite shapes ---------------------------------------------------------------------------------------

    private static NodeLayout Fraction(ExpressionNode expression, NodeLayout numerator, NodeLayout denominator, double cw, double lh, double scale, bool ownsChildren = true)
    {
        var width = Math.Max(numerator.Width, denominator.Width) + cw;
        var gap = Math.Max(2 * scale, cw * .2);
        var barHeight = Math.Max(1, scale);
        var numeratorX = (width - numerator.Width) / 2;
        var denominatorX = (width - denominator.Width) / 2;
        var denominatorY = numerator.Height + gap + barHeight + gap;
        var barY = numerator.Height + gap + barHeight / 2;
        // The fraction's baseline sits a short distance below the bar so a surrounding operator or neighbour lines up with the bar.
        var baseline = barY + lh * .3;
        if (ownsChildren)
            return new(expression, width, denominatorY + denominator.Height, baseline,
                [(0, numerator, numeratorX, 0), (1, denominator, denominatorX, denominatorY)],
                [(ExpressionLayoutDecorationKind.FractionBar, 0, barY, width, barY)], []);
        // A rational value has no child nodes: the digits are runs of the value's own box.
        var runs = new List<ExpressionTextRun>();
        runs.AddRange(Shift(numerator.Runs, numeratorX, 0));
        runs.AddRange(Shift(denominator.Runs, denominatorX, denominatorY));
        return new(expression, width, denominatorY + denominator.Height, baseline, [],
            [(ExpressionLayoutDecorationKind.FractionBar, 0, barY, width, barY)], runs);
    }

    private static NodeLayout Power(BinaryExpression power, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var baseLayout = Measure(power.Left, options, scale, false);
        var exponent = Measure(power.Right, options, scale * ExponentScale, false);
        var parenthesize = NeedsPowerBaseBrackets(power.Left);
        var bracketWidth = parenthesize ? cw * .6 : 0;
        var raise = Math.Max(0, exponent.Height - baseLayout.Baseline + lh * .2);
        var baseX = bracketWidth;
        var exponentX = bracketWidth * 2 + baseLayout.Width;
        var runs = new List<ExpressionTextRun>();
        if (parenthesize)
        {
            var stretch = Math.Max(1, baseLayout.Height / lh);
            runs.Add(new("(", 0, raise, lh, stretch));
            runs.Add(new(")", baseX + baseLayout.Width, raise, lh, stretch));
        }
        return new(power, exponentX + exponent.Width, raise + baseLayout.Height, raise + baseLayout.Baseline,
            [(0, baseLayout, baseX, raise), (1, exponent, exponentX, 0)], [], runs);
    }

    private static bool NeedsPowerBaseBrackets(ExpressionNode node) => node switch
    {
        BinaryExpression => true,
        UnaryExpression => true,
        NumericValueExpression { Value.Kind: NumericKind.Rational } => true,
        NumericValueExpression { Value.Kind: NumericKind.Integer } value => value.Value.IntegerValue.Sign < 0,
        NumericValueExpression { Value.Kind: NumericKind.Approximate } value => value.Value.ApproximateValue < 0,
        LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal => literal.Value.StartsWith('-'),
        _ => false
    };

    private static int Precedence(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "/" or "^" } => 6,
        BinaryExpression { Operator: "*" } => 3,
        BinaryExpression { Operator: "+" or "-" } => 2,
        BinaryExpression => 1,
        UnaryExpression => 4,
        _ => 6
    };

    private static bool IsSignedOperand(ExpressionNode node) => node is UnaryExpression { Operator: "-" }
        || node is NumericValueExpression { Value.Kind: NumericKind.Integer } integer && integer.Value.IntegerValue.Sign < 0
        || node is LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal && literal.Value.StartsWith('-');

    private static NodeLayout Infix(BinaryExpression binary, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var parentPrecedence = Precedence(binary);
        // "a + (-b)" reads as "a - b": the right operand's own sign is drawn as the operator.
        // A negative number on the right folds the same way: "x + (-5)" is drawn "x − 5".
        var negativeNumber = binary.Operator == "+" && binary.Right is not UnaryExpression && IsSignedOperand(binary.Right);
        var foldedSign = binary.Operator == "+" && (binary.Right is UnaryExpression { Operator: "-" } || negativeNumber);
        var glyph = foldedSign ? "−" : binary.Operator switch
        {
            "*" => "×", "-" => "−", "<=" => "≤", ">=" => "≥", "!=" => "≠", var other => other
        };
        var left = Measure(binary.Left, options, scale, false);
        var right = negativeNumber
            ? TextLeaf(binary.Right, ReadableMathFormatter.Format(binary.Right).TrimStart('-', '−'), cw, lh, 1)
            : Measure(binary.Right, options, scale, foldedSign);
        var row = new Row(lh);
        row.Group(Precedence(binary.Left) < parentPrecedence, cw, () => row.Child(0, left));
        if (Juxtaposed(binary)) row.Text("", cw, 0, binary.Left is NumericValueExpression { Value.Kind: NumericKind.Rational } or BinaryExpression { Operator: "/" } ? cw * .5 : cw * .15);
        else row.Text(glyph, cw, cw * .5, cw * (TextLength(glyph) + 1));
        var rightNeedsBrackets = !foldedSign &&
            (Precedence(binary.Right) < parentPrecedence || Precedence(binary.Right) == parentPrecedence && binary.Operator is "-" || IsSignedOperand(binary.Right) && binary.Operator is not "=");
        row.Group(rightNeedsBrackets, cw, () => row.Child(1, right));
        return row.Finish(binary);
    }

    /// <summary>A product of a number or symbol and a symbol, power or function is written side by side (6xy, x²y), as in print; a number on the right keeps the sign (x × 2).</summary>
    private static bool Juxtaposed(BinaryExpression product)
    {
        if (product.Operator != "*") return false;
        static bool IsSymbolic(ExpressionNode node) => node is SymbolExpression or NamedConstantExpression
            || node is BinaryExpression { Operator: "^", Left: SymbolExpression or NamedConstantExpression }
            || node is FunctionExpression { Name: not "vector" and not "abs" and not "norm" };
        static bool IsFactor(ExpressionNode node) => node is NumericValueExpression or LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } || IsSymbolic(node)
            || node is BinaryExpression { Operator: "*" } inner && Juxtaposed(inner);
        return IsSymbolic(product.Right) && IsFactor(product.Left) && !IsSignedOperand(product.Left);
    }

    private static NodeLayout Prefix(UnaryExpression unary, ExpressionLayoutOptions options, double scale, double cw, double lh, bool hideSign)
    {
        var operand = Measure(unary.Operand, options, scale, false);
        var row = new Row(lh);
        if (!hideSign) row.Text(unary.Operator == "-" ? "−" : unary.Operator, cw);
        row.Group(unary.Operand is BinaryExpression { Operator: not "/" and not "^" } or UnaryExpression, cw, () => row.Child(0, operand));
        return row.Finish(unary);
    }

    private static NodeLayout Call(FunctionExpression function, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        if (function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 1)
            return Radical(function, Measure(function.Arguments[0], options, scale, false), null, cw, lh, scale);
        if (function.Name.Equals("root", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 2)
            return Radical(function, Measure(function.Arguments[1], options, scale, false), Measure(function.Arguments[0], options, scale * ExponentScale, false), cw, lh, scale);
        if (function.Name.Equals("exp", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 1)
            return Power(new BinaryExpression("^", new NamedConstantExpression("e", Math.E.ToString("R", System.Globalization.CultureInfo.InvariantCulture)), function.Arguments[0]), options, scale, cw, lh);
        if (IsDerivative(function)) return Derivative(function, options, scale, cw, lh);
        if (function.Name.Equals("limit", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 3 && function.Arguments[1] is SymbolExpression)
            return Limit(function, options, scale, cw, lh);
        if (function.Name.Equals("vector", StringComparison.OrdinalIgnoreCase))
        {
            // A vector is written as a row between angle brackets, <a, b, c>; a column of entries in square brackets is a matrix.
            var components = new Row(lh);
            components.Open(cw, "⟨");
            for (var index = 0; index < function.Arguments.Length; index++)
            {
                if (index > 0) components.Text(",", cw, cw * .5, cw * 1.5);
                components.Child(index, Measure(function.Arguments[index], options, scale, false));
            }
            components.Close(cw, "⟩");
            return components.Finish(function);
        }
        var row = new Row(lh);
        var isNorm = function.Name.Equals("norm", StringComparison.OrdinalIgnoreCase);
        if ((isNorm || function.Name.Equals("abs", StringComparison.OrdinalIgnoreCase)) && function.Arguments.Length == 1)
        {
            var bar = isNorm ? "‖" : "|";
            row.Open(cw, bar);
            row.Child(0, Measure(function.Arguments[0], options, scale, false));
            row.Close(cw, bar);
            return row.Finish(function);
        }
        var displayName = DisplayName(function.Name);
        // The operator symbols are wider than the characters they replace and would otherwise touch the bracket that follows.
        row.Text(displayName, cw, 0, displayName == function.Name ? null : TextWidth(displayName, cw) + cw * .35);
        // A field written with its own brackets is not wrapped again: ∇·⟨P, Q, R⟩ reads as one object, where ∇·(⟨P, Q, R⟩) looks like doubled brackets.
        if (function.Name is "nabladot" or "nablacross" && function.Arguments is [FunctionExpression { Name: "vector" } field])
        {
            row.Child(0, Measure(field, options, scale, false));
            return row.Finish(function);
        }
        row.Open(cw);
        for (var index = 0; index < function.Arguments.Length; index++)
        {
            if (index > 0) row.Text(",", cw, cw * .5, cw * 1.5);
            row.Child(index, Measure(function.Arguments[index], options, scale, false));
        }
        row.Close(cw);
        return row.Finish(function);
    }

    /// <summary>The symbol a call is written with: the nabla operators are named in ASCII in the tree and drawn as ∇, ∇², ∇· and ∇×.</summary>
    private static string DisplayName(string name) => name switch
    {
        "nabla" => "∇", "nabla2" => "∇²", "nabladot" => "∇·", "nablacross" => "∇×", _ => name
    };

    private const double LimitScale = ExponentScale;

    private static bool IsDerivative(FunctionExpression function)
        => (function.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) || function.Name.Equals("partial", StringComparison.OrdinalIgnoreCase))
            && function.Arguments.Length is 2 or 3 && function.Arguments[1] is SymbolExpression && OrderOf(function) is not null;

    /// <summary>The order of a derivative call: 1 for diff(f, x), n for diff(f, x, n) with a whole number n from 1 to 9.</summary>
    private static int? OrderOf(FunctionExpression function)
    {
        if (function.Arguments.Length == 2) return 1;
        return function.Arguments[2] is LiteralExpression { LiteralKind: LiteralKind.Integer } literal && int.TryParse(literal.Value, out var order) && order is >= 1 and <= 9 ? order : null;
    }

    private static string Superscript(int order) => order == 1 ? "" : "⁰¹²³⁴⁵⁶⁷⁸⁹"[order].ToString();

    /// <summary>A body that binds looser than a product needs brackets once an operator sits in front of it.</summary>
    private static bool BodyNeedsBrackets(ExpressionNode body) => body is BinaryExpression { Operator: "+" or "-" } or UnaryExpression;

    private static NodeLayout LargeOperator(BoundExpression series, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var limitScale = scale * LimitScale;
        var limitCw = options.CharacterWidth * limitScale;
        var limitLh = options.LineHeight * limitScale;
        var upper = Measure(series.Upper!, options, limitScale, false);
        var lowerRow = new Row(limitLh);
        lowerRow.Text($"{series.BinderName}=", limitCw);
        lowerRow.Child(1, Measure(series.Lower!, options, limitScale, false));
        var lower = lowerRow.FinishAsRow();
        var glyph = series.BinderKind == "summation" ? "\u2211" : "\u220F";
        var glyphHeight = lh * 1.5;
        var glyphWidth = cw * 1.4;
        var gap = lh * .1;
        var width = Math.Max(glyphWidth, Math.Max(lower.Width, upper.Width));
        var glyphY = upper.Height + gap;
        var lowerY = glyphY + glyphHeight + gap;
        var lowerX = (width - lower.Width) / 2;
        var children = new List<(int, NodeLayout, double, double)> { (2, upper, (width - upper.Width) / 2, 0) };
        children.AddRange(lower.Children.Select(child => (child.Index, child.Layout, lowerX + child.X, lowerY + child.Y)));
        var runs = new List<ExpressionTextRun> { new(glyph, (width - glyphWidth) / 2, glyphY + (glyphHeight - lh) / 2, lh, glyphHeight / lh) };
        runs.AddRange(Shift(lower.Runs, lowerX, lowerY));
        var operatorLayout = new NodeLayout(null, width, lowerY + lower.Height, glyphY + glyphHeight / 2 + lh * .25, children, [], runs);
        var row = new Row(lh);
        row.Embed(series, operatorLayout);
        row.Text("", cw, 0, cw * .3);
        row.Group(BodyNeedsBrackets(series.Body), cw, () => row.Child(0, Measure(series.Body, options, scale, false)));
        return row.Finish(series);
    }

    private static NodeLayout Integral(BoundExpression integral, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var glyphHeight = lh * 1.8;
        var glyphWidth = cw * .9;
        var children = new List<(int, NodeLayout, double, double)>();
        var limitWidth = 0d;
        if (integral.Lower is not null && integral.Upper is not null)
        {
            var upper = Measure(integral.Upper, options, scale * LimitScale, false);
            var lower = Measure(integral.Lower, options, scale * LimitScale, false);
            limitWidth = Math.Max(upper.Width, lower.Width) + cw * .1;
            // Tall limits grow the box instead of overlapping each other or leaving the top edge.
            var lowerTop = Math.Max(upper.Height, glyphHeight - lower.Height);
            children.Add((2, upper, glyphWidth + cw * .1, 0));
            children.Add((1, lower, glyphWidth + cw * .1, lowerTop));
        }
        var runs = new List<ExpressionTextRun> { new("\u222B", 0, (glyphHeight - lh) / 2, lh, glyphHeight / lh) };
        var height = Math.Max(glyphHeight, children.Count == 0 ? 0 : children.Max(child => child.Item4 + child.Item2.Height));
        var operatorLayout = new NodeLayout(null, glyphWidth + limitWidth, height, glyphHeight / 2 + lh * .25, children, [], runs);
        var row = new Row(lh);
        row.Embed(integral, operatorLayout);
        row.Text("", cw, 0, cw * .3);
        row.Child(0, Measure(integral.Body, options, scale, false));
        var differential = $"d{integral.BinderName}";
        row.Text(differential, cw, cw * .3, cw * (TextLength(differential) + .6));
        return row.Finish(integral);
    }

    private static NodeLayout Derivative(FunctionExpression function, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var symbol = function.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) ? "d" : "\u2202";
        var variable = ((SymbolExpression)function.Arguments[1]).Name;
        var order = Superscript(OrderOf(function)!.Value);
        var fraction = Fraction(function, TextLeaf(null, symbol + order, cw, lh, 1), TextLeaf(null, symbol + variable + order, cw, lh, 1), cw, lh, scale, ownsChildren: false);
        var row = new Row(lh);
        row.Embed(function, fraction);
        row.Text("", cw, 0, cw * .3);
        row.Group(function.Arguments[0] is BinaryExpression { Operator: not "/" and not "^" } or UnaryExpression, cw, () => row.Child(0, Measure(function.Arguments[0], options, scale, false)));
        return row.Finish(function);
    }

    private static NodeLayout Limit(FunctionExpression function, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var limitScale = scale * LimitScale;
        var limitCw = options.CharacterWidth * limitScale;
        var limitLh = options.LineHeight * limitScale;
        var under = new Row(limitLh);
        under.Child(1, Measure(function.Arguments[1], options, limitScale, false));
        under.Text("\u2192", limitCw, limitCw * .3, limitCw * 2);
        under.Child(2, Measure(function.Arguments[2], options, limitScale, false));
        var sub = under.FinishAsRow();
        var label = "lim";
        var labelWidth = TextWidth(label, cw);
        var width = Math.Max(labelWidth, sub.Width);
        var subX = (width - sub.Width) / 2;
        var children = sub.Children.Select(child => (child.Index, child.Layout, subX + child.X, lh + child.Y)).ToList();
        var runs = new List<ExpressionTextRun> { new(label, (width - labelWidth) / 2, 0, lh) };
        runs.AddRange(Shift(sub.Runs, subX, lh));
        var operatorLayout = new NodeLayout(null, width, lh + sub.Height, lh * .75, children, [], runs);
        var row = new Row(lh);
        row.Embed(function, operatorLayout);
        row.Text("", cw, 0, cw * .3);
        row.Group(BodyNeedsBrackets(function.Arguments[0]), cw, () => row.Child(0, Measure(function.Arguments[0], options, scale, false)));
        return row.Finish(function);
    }

    /// <summary>Lays entries out in aligned columns between stretched delimiters; cell indexes are the owner's child indexes.</summary>
    private static NodeLayout Grid(ExpressionNode owner, int rows, int columns, Func<int, NodeLayout> cell, double cw, double lh, string open, string close)
    {
        var cells = Enumerable.Range(0, rows * columns).Select(cell).ToArray();
        var columnWidths = Enumerable.Range(0, columns).Select(c => Enumerable.Range(0, rows).Max(r => cells[r * columns + c].Width)).ToArray();
        var above = Enumerable.Range(0, rows).Select(r => Enumerable.Range(0, columns).Max(c => cells[r * columns + c].Baseline)).ToArray();
        var below = Enumerable.Range(0, rows).Select(r => Enumerable.Range(0, columns).Max(c => cells[r * columns + c].Height - cells[r * columns + c].Baseline)).ToArray();
        var bracketWidth = cw * .7;
        var columnGap = cw * 1.2;
        var rowGap = lh * .25;
        var children = new List<(int, NodeLayout, double, double)>();
        var y = 0d;
        for (var r = 0; r < rows; r++)
        {
            var x = bracketWidth;
            for (var c = 0; c < columns; c++)
            {
                var layout = cells[r * columns + c];
                children.Add((r * columns + c, layout, x + (columnWidths[c] - layout.Width) / 2, y + above[r] - layout.Baseline));
                x += columnWidths[c] + columnGap;
            }
            y += above[r] + below[r] + rowGap;
        }
        var height = Math.Max(lh, y - rowGap);
        var width = bracketWidth * 2 + columnWidths.Sum() + columnGap * (columns - 1);
        var stretch = Math.Max(1, height / lh);
        var runs = new List<ExpressionTextRun> { new(open, 0, 0, lh, stretch), new(close, width - bracketWidth, 0, lh, stretch) };
        return new(owner, width, height, height / 2 + lh * .25, children, [], runs);
    }

    private static NodeLayout Radical(ExpressionNode expression, NodeLayout radicand, NodeLayout? index, double cw, double lh, double scale)
    {
        var radicalWidth = cw * .8;
        var topGap = Math.Max(2 * scale, lh * .12);
        var hookBaseline = radicand.Baseline + topGap;
        var indexLift = index is null ? 0 : Math.Max(0, index.Height - hookBaseline * .45);
        var indexWidth = index is null ? 0 : index.Width;
        var x = indexWidth;
        var children = new List<(int, NodeLayout, double, double)> { (0, radicand, x + radicalWidth, topGap + indexLift) };
        if (index is not null) children.Add((1, index, 0, 0));
        var top = indexLift;
        var height = Math.Max(lh, radicand.Height + topGap) + indexLift;
        // The sign spans the whole radicand: the V bottoms out at the bottom of the box (not the baseline) so a tall
        // radicand such as a fraction is fully enclosed, and the long stroke rises to the vinculum.
        var signHeight = height - top;
        var bottom = height;
        var tickY = top + signHeight * .6;
        return new(expression, x + radicalWidth + radicand.Width, height, radicand.Baseline + topGap + indexLift, children,
        [
            (ExpressionLayoutDecorationKind.RadicalHookSegment, x, tickY, x + radicalWidth * .18, tickY - signHeight * .06),
            (ExpressionLayoutDecorationKind.RadicalHookSegment, x + radicalWidth * .18, tickY - signHeight * .06, x + radicalWidth * .45, bottom),
            (ExpressionLayoutDecorationKind.RadicalHookSegment, x + radicalWidth * .45, bottom, x + radicalWidth, top + topGap),
            (ExpressionLayoutDecorationKind.RadicalVinculum, x + radicalWidth, top + topGap, x + radicalWidth + radicand.Width, top + topGap)
        ], []);
    }

    private static NodeLayout Cases(PiecewiseExpression piecewise, ExpressionLayoutOptions options, double scale, double cw, double lh)
    {
        var rows = new List<RowLayout>();
        for (var branch = 0; branch < piecewise.Branches.Length; branch++)
        {
            var row = new Row(lh);
            row.Child(branch * 2 + 1, Measure(piecewise.Branches[branch].Value, options, scale, false));
            row.Text("if", cw, cw, cw * (2 + 2));
            row.Child(branch * 2, Measure(piecewise.Branches[branch].Condition, options, scale, false));
            rows.Add(row.FinishAsRow());
        }
        if (piecewise.Otherwise is not null)
        {
            var row = new Row(lh);
            row.Child(piecewise.Branches.Length * 2, Measure(piecewise.Otherwise, options, scale, false));
            row.Text("otherwise", cw, cw, cw * (9 + 2));
            rows.Add(row.FinishAsRow());
        }
        var braceWidth = cw * 1.2;
        var gap = lh * .2;
        var children = new List<(int, NodeLayout, double, double)>();
        var y = 0d;
        var width = 0d;
        var runs = new List<ExpressionTextRun>();
        foreach (var row in rows)
        {
            foreach (var child in row.Children) children.Add((child.Index, child.Layout, braceWidth + child.X, y + child.Y));
            runs.AddRange(Shift(row.Runs, braceWidth, y));
            width = Math.Max(width, row.Width);
            y += row.Height + gap;
        }
        var height = Math.Max(lh, y - gap);
        runs.Add(new("{", 0, 0, lh, Math.Max(1, height / lh)));
        return new(piecewise, braceWidth + width, height, rows[0].Baseline, children, [], runs);
    }

    private static IEnumerable<ExpressionTextRun> Shift(IReadOnlyList<ExpressionTextRun> runs, double dx, double dy)
        => runs.Select(run => run with { X = run.X + dx, Y = run.Y + dy });

    // ---- placement ----------------------------------------------------------------------------------------------

    private static void Place(NodeLayout layout, double x, double y, string path, IList<ExpressionLayoutBox> boxes, ICollection<ExpressionLayoutDecoration> decorations)
    {
        if (layout.Expression is not null)
            boxes.Add(new(path, layout.Expression, x, y, layout.Width, layout.Height, y + layout.Baseline, Runs: Shift(layout.Runs, x, y).ToArray()));
        foreach (var decoration in layout.Decorations)
            decorations.Add(new($"{path}.{decorations.Count}", decoration.Kind, x + decoration.StartX, y + decoration.StartY, x + decoration.EndX, y + decoration.EndY));
        foreach (var child in layout.Children)
            Place(child.Layout, x + child.X, y + child.Y, $"{path}.{child.Index}", boxes, decorations);
    }

    private sealed record NodeLayout(ExpressionNode? Expression, double Width, double Height, double Baseline,
        IReadOnlyList<(int Index, NodeLayout Layout, double X, double Y)> Children,
        IReadOnlyList<(ExpressionLayoutDecorationKind Kind, double StartX, double StartY, double EndX, double EndY)> Decorations,
        IReadOnlyList<ExpressionTextRun> Runs);

    /// <summary>Accumulates baseline-aligned children and text so a node's height always contains its tallest argument.</summary>
    private sealed class Row
    {
        private readonly double _lineHeight;
        private readonly List<Item> _items = [];
        private double _x;

        public Row(double lineHeight) => _lineHeight = lineHeight;

        private sealed record Item(int? ChildIndex, NodeLayout? Layout, ExpressionTextRun? Run, double X, double Width, double Baseline, double Height, bool IsDelimiter);

        public void Child(int index, NodeLayout layout)
        {
            _items.Add(new(index, layout, null, _x, layout.Width, layout.Baseline, layout.Height, false));
            _x += layout.Width;
        }

        /// <summary>A layout that belongs to the row's own node (a value with no child nodes).</summary>
        public void Embed(ExpressionNode owner, NodeLayout layout)
        {
            _items.Add(new(null, layout, null, _x, layout.Width, layout.Baseline, layout.Height, false));
            _x += layout.Width;
        }

        public void Text(string text, double characterWidth, double leading = 0, double? width = null)
        {
            var advance = width ?? TextWidth(text, characterWidth);
            _items.Add(new(null, null, new(text, _x + leading, 0, _lineHeight), _x, advance, _lineHeight * .75, _lineHeight, false));
            _x += advance;
        }

        public void Open(double characterWidth, string glyph = "(") => Delimiter(glyph, characterWidth);
        public void Close(double characterWidth, string glyph = ")") => Delimiter(glyph, characterWidth);

        private void Delimiter(string glyph, double characterWidth)
        {
            var width = characterWidth * .6;
            _items.Add(new(null, null, new(glyph, _x, 0, _lineHeight), _x, width, _lineHeight * .75, _lineHeight, true));
            _x += width;
        }

        public void Group(bool brackets, double characterWidth, Action body)
        {
            if (brackets) Open(characterWidth);
            body();
            if (brackets) Close(characterWidth);
        }

        public NodeLayout Finish(ExpressionNode expression) => Build(expression);

        public RowLayout FinishAsRow()
        {
            var layout = Build(null);
            return new(layout.Width, layout.Height, layout.Baseline,
                layout.Children.Select(child => (child.Index, child.Layout, child.X, child.Y)).ToArray(), layout.Runs);
        }

        private NodeLayout Build(ExpressionNode? expression)
        {
            var content = _items.Where(item => !item.IsDelimiter).ToArray();
            var above = content.Length == 0 ? _lineHeight * .75 : content.Max(item => item.Baseline);
            var below = content.Length == 0 ? _lineHeight * .25 : content.Max(item => item.Height - item.Baseline);
            above = Math.Max(above, _lineHeight * .75);
            below = Math.Max(below, _lineHeight * .25);
            var height = above + below;
            var stretch = Math.Max(1, height / _lineHeight);
            var children = new List<(int, NodeLayout, double, double)>();
            var runs = new List<ExpressionTextRun>();
            var extraChildren = new List<(int, NodeLayout, double, double)>();
            foreach (var item in _items)
            {
                if (item.Run is { } run)
                {
                    runs.Add(item.IsDelimiter ? run with { Y = 0, StretchY = stretch } : run with { Y = above - item.Baseline });
                }
                else if (item.Layout is { } layout)
                {
                    var y = above - item.Baseline;
                    if (item.ChildIndex is { } index) children.Add((index, layout, item.X, y));
                    else
                    {
                        // Owned content: lift its runs and decorations into this node.
                        runs.AddRange(Shift(layout.Runs, item.X, y));
                        extraChildren.Add((-1, layout, item.X, y));
                        foreach (var ownedChild in layout.Children)
                            children.Add((ownedChild.Index, ownedChild.Layout, item.X + ownedChild.X, y + ownedChild.Y));
                    }
                }
            }
            var ordered = children.OrderBy(child => child.Item1).ToArray();
            var decorations = extraChildren.SelectMany(owned => owned.Item2.Decorations.Select(d =>
                (d.Kind, d.StartX + owned.Item3, d.StartY + owned.Item4, d.EndX + owned.Item3, d.EndY + owned.Item4))).ToArray();
            return new(expression, Math.Max(_x, 1), height, above, ordered, decorations, runs);
        }
    }

    private sealed record RowLayout(double Width, double Height, double Baseline,
        IReadOnlyList<(int Index, NodeLayout Layout, double X, double Y)> Children, IReadOnlyList<ExpressionTextRun> Runs);
}
