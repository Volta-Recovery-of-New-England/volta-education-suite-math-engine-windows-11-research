using System.Text.Json;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

/// <summary>The written forms the bridge moves between. The lab is always one side of a conversion.</summary>
public enum LabNotation { Lab, TiNspire, Casio }

public static class LabNotations
{
    public static LabMessage NameOf(LabNotation notation) => notation switch
    {
        LabNotation.Lab => LabMessages.BridgeNotationLab,
        LabNotation.TiNspire => LabMessages.BridgeModeTi,
        LabNotation.Casio => LabMessages.BridgeModeCasio,
        _ => throw new ArgumentOutOfRangeException(nameof(notation))
    };

    public static bool IsCalculator(LabNotation notation) => notation is LabNotation.TiNspire or LabNotation.Casio;
}

/// <summary>Whether a function behaves the same on both sides. Entries that differ are flagged by the converters, never mapped silently.</summary>
public enum LabMappingBehavior { Same, Notice, Differs }

/// <summary>How a function is written. Most are calls; a few are written after their number or as a power of e.</summary>
public enum LabMappingStyle { Call, PowerOfE, Postfix }

/// <summary>
/// One row of the function name table. The converters read these rows and hard-code no names. A null calculator name
/// means that calculator has no way to write the function, so a conversion to it is flagged.
/// </summary>
public sealed record LabFunctionMapping(
    string Lab,
    string? TiNspire,
    string? Casio,
    LabMappingBehavior Behavior,
    LabMessage? Note,
    int MinArguments = 1,
    int MaxArguments = 1,
    bool TiReversed = false,
    bool CasioReversed = false,
    string[]? Aliases = null,
    LabMappingStyle Style = LabMappingStyle.Call)
{
    public string? NameFor(LabNotation notation) => notation switch
    {
        LabNotation.Lab => Lab,
        LabNotation.TiNspire => TiNspire,
        LabNotation.Casio => Casio,
        _ => throw new ArgumentOutOfRangeException(nameof(notation))
    };

    /// <summary>True when the two arguments are written in the opposite order from the lab on this calculator.</summary>
    public bool ReversedFor(LabNotation notation) => notation switch
    {
        LabNotation.TiNspire => TiReversed,
        LabNotation.Casio => CasioReversed,
        _ => false
    };

    public bool TakesArguments(int count) => count >= MinArguments && count <= MaxArguments;

    public bool Matches(string name, LabNotation notation)
        => string.Equals(NameFor(notation), name, StringComparison.OrdinalIgnoreCase)
           || (Aliases?.Any(alias => string.Equals(alias, name, StringComparison.OrdinalIgnoreCase)) ?? false);
}

/// <summary>The function name table that both converters, the diff view and the keystroke preview read.</summary>
public static class LabFunctionMappings
{
    public static IReadOnlyList<LabFunctionMapping> Entries { get; } =
    [
        new("sin", "sin", "sin", LabMappingBehavior.Notice, LabMessages.MapNoteAngle),
        new("cos", "cos", "cos", LabMappingBehavior.Notice, LabMessages.MapNoteAngle),
        new("tan", "tan", "tan", LabMappingBehavior.Notice, LabMessages.MapNoteAngle),
        new("asin", "sin⁻¹", "sin⁻¹", LabMappingBehavior.Notice, LabMessages.MapNoteAngle, Aliases: ["arcsin"]),
        new("acos", "cos⁻¹", "cos⁻¹", LabMappingBehavior.Notice, LabMessages.MapNoteAngle, Aliases: ["arccos"]),
        new("atan", "tan⁻¹", "tan⁻¹", LabMappingBehavior.Notice, LabMessages.MapNoteAngle, Aliases: ["arctan"]),
        new("sinh", "sinh", "sinh", LabMappingBehavior.Same, null),
        new("cosh", "cosh", "cosh", LabMappingBehavior.Same, null),
        new("tanh", "tanh", "tanh", LabMappingBehavior.Same, null),
        new("asinh", "sinh⁻¹", "sinh⁻¹", LabMappingBehavior.Same, null, Aliases: ["arcsinh", "arsinh"]),
        new("acosh", "cosh⁻¹", "cosh⁻¹", LabMappingBehavior.Same, null, Aliases: ["arccosh", "arcosh"]),
        new("atanh", "tanh⁻¹", "tanh⁻¹", LabMappingBehavior.Same, null, Aliases: ["arctanh", "artanh"]),
        new("sqrt", "√", "√", LabMappingBehavior.Same, null, Aliases: ["sqrt"]),
        new("ln", "ln", "ln", LabMappingBehavior.Same, null),
        new("log10", "log", "log", LabMappingBehavior.Notice, LabMessages.MapNoteLogCommon),
        new("log", "log", "log", LabMappingBehavior.Notice, LabMessages.MapNoteLogArguments, MinArguments: 2, MaxArguments: 2, CasioReversed: true),
        new("exp", "e^", "e^", LabMappingBehavior.Notice, LabMessages.MapNoteExp, Aliases: ["exp"], Style: LabMappingStyle.PowerOfE),
        new("abs", "abs", "Abs", LabMappingBehavior.Same, null),
        new("floor", "floor", "Intg", LabMappingBehavior.Notice, LabMessages.MapNoteFloor),
        new("ceil", "ceiling", null, LabMappingBehavior.Same, null, Aliases: ["ceil"]),
        new("sign", "sign", null, LabMappingBehavior.Same, null),
        new("min", "min", "Min", LabMappingBehavior.Same, null, MinArguments: 2, MaxArguments: 8),
        new("max", "max", "Max", LabMappingBehavior.Same, null, MinArguments: 2, MaxArguments: 8),
        new("root", "root", null, LabMappingBehavior.Notice, LabMessages.MapNoteRoot, MinArguments: 2, MaxArguments: 2, TiReversed: true),
        new("factorial", "!", "!", LabMappingBehavior.Notice, LabMessages.MapNoteFactorial, Aliases: ["fact"], Style: LabMappingStyle.Postfix),
        new("ncr", "nCr", null, LabMappingBehavior.Same, null, MinArguments: 2, MaxArguments: 2, Aliases: ["comb", "binomial"]),
        new("npr", "nPr", null, LabMappingBehavior.Same, null, MinArguments: 2, MaxArguments: 2, Aliases: ["perm"])
    ];

    /// <summary>The row for a function name as written in the given notation, taking the argument count into account.</summary>
    public static LabFunctionMapping? Find(string name, LabNotation notation, int argumentCount)
        => Entries.FirstOrDefault(entry => entry.Matches(name, notation) && entry.TakesArguments(argumentCount));

    /// <summary>True when the name is in the table for this notation at some argument count.</summary>
    public static bool Knows(string name, LabNotation notation) => Entries.Any(entry => entry.Matches(name, notation));
}

public enum LabConversionFlagKind { NoEquivalent, UnknownFunction, BehaviorDiffers, ArgumentCount, UnsupportedSymbol, Unbalanced, Stray }

/// <summary>A part of the expression that could not be converted. Positions refer to the text that was converted.</summary>
public sealed record LabConversionFlag(int Start, int Length, string Text, LabConversionFlagKind Kind, string Reason, bool Accepted = false);

/// <summary>A part that was converted, with something the person should know about how it behaves.</summary>
public sealed record LabConversionNote(int Start, int Length, string Text, string Note);

public enum LabConversionState { Converted, Incomplete, Rejected }

/// <summary>
/// The outcome of one conversion. The output only counts as converted once every flag has been resolved or accepted by the
/// person, and a flag is never cleared by anything else.
/// </summary>
public sealed record LabConversion(
    string Source,
    LabNotation From,
    LabNotation To,
    string Output,
    IReadOnlyList<LabConversionFlag> Flags,
    IReadOnlyList<LabConversionNote> Notes,
    LabParseOutcome? LabForm,
    LabRoundTripReport? RoundTrip,
    string? ReadBack,
    LabMessage? Refusal,
    string? Detail)
{
    public IReadOnlyList<LabConversionFlag> OpenFlags => Flags.Where(flag => !flag.Accepted).ToArray();

    public LabConversionState State => Refusal is not null ? LabConversionState.Rejected : OpenFlags.Count > 0 ? LabConversionState.Incomplete : LabConversionState.Converted;

    /// <summary>True only when converting the calculator text back gave an expression the lab proved equivalent.</summary>
    public bool IsVerified => RoundTrip?.Status is LabRoundTripStatus.Equivalent or LabRoundTripStatus.EquivalentWithConditions;

    /// <summary>The text on the lab side of this conversion.</summary>
    public string LabText => From == LabNotation.Lab ? Source : Output;

    public LabConversion Accept(int flagIndex)
    {
        if (flagIndex < 0 || flagIndex >= Flags.Count) throw new ArgumentOutOfRangeException(nameof(flagIndex));
        var flags = Flags.ToArray();
        flags[flagIndex] = flags[flagIndex] with { Accepted = true };
        return this with { Flags = flags };
    }

    public LabConversion AcceptAll() => this with { Flags = Flags.Select(flag => flag with { Accepted = true }).ToArray() };
}

/// <summary>
/// Rewrites notation between the lab and a calculator. It changes how an expression is written and never what it means:
/// nothing here evaluates anything, and anything the table cannot convert is flagged and left as it was written.
/// </summary>
public static class LabCalculatorBridge
{
    public static LabConversion Convert(string? source, LabNotation from, LabNotation to)
    {
        if (!Enum.IsDefined(from)) throw new ArgumentOutOfRangeException(nameof(from));
        if (!Enum.IsDefined(to)) throw new ArgumentOutOfRangeException(nameof(to));
        if ((from == LabNotation.Lab) == (to == LabNotation.Lab)) throw new ArgumentException("One side of a conversion must be the lab and the other a calculator.");
        source ??= string.Empty;
        return from == LabNotation.Lab ? FromLab(source, to) : ToLab(source, from);
    }

    private static LabConversion ToLab(string source, LabNotation calculator)
    {
        if (string.IsNullOrWhiteSpace(source)) return Refused(source, calculator, LabNotation.Lab, LabMessages.BridgeEmpty, null);
        var rewrite = Rewrite(source, calculator, LabNotation.Lab);
        var parser = new LabExpressionParser();
        var parsed = parser.Parse(rewrite.Text, LabInputOrigin.Pasted);
        if (!parsed.IsParsed)
            return new(source, calculator, LabNotation.Lab, rewrite.Text, rewrite.Flags, rewrite.Notes, parsed, null, null, LabMessages.BridgeOutputUnreadable, parsed.Diagnostic);
        var back = Rewrite(Rewrite(rewrite.Text, LabNotation.Lab, calculator).Text, calculator, LabNotation.Lab).Text;
        return new(source, calculator, LabNotation.Lab, rewrite.Text, rewrite.Flags, rewrite.Notes, parsed, null, back, null, null);
    }

    private static LabConversion FromLab(string source, LabNotation calculator)
    {
        if (string.IsNullOrWhiteSpace(source)) return Refused(source, LabNotation.Lab, calculator, LabMessages.BridgeEmpty, null);
        var parsed = new LabExpressionParser().Parse(source, LabInputOrigin.Typed);
        if (!parsed.IsParsed)
            return new(source, LabNotation.Lab, calculator, string.Empty, [], [], parsed, null, null, LabMessages.BridgeSourceUnreadable, parsed.Diagnostic);
        var rewrite = Rewrite(source, LabNotation.Lab, calculator);
        var back = Rewrite(rewrite.Text, calculator, LabNotation.Lab).Text;
        var report = new LabRoundTripChecker().Compare(source, back);
        var refusal = report.Status == LabRoundTripStatus.Different && rewrite.Flags.Count == 0 ? LabMessages.BridgeRoundTripDifferent : null;
        return new(source, LabNotation.Lab, calculator, rewrite.Text, rewrite.Flags, rewrite.Notes, parsed, report, back, refusal, null);
    }

    private static LabConversion Refused(string source, LabNotation from, LabNotation to, LabMessage refusal, string? detail)
        => new(source, from, to, string.Empty, [], [], null, null, null, refusal, detail);

    internal static RewriteResult Rewrite(string source, LabNotation from, LabNotation to)
    {
        var rewriter = new Rewriter(source, from, to);
        var text = rewriter.Run();
        return new(text, rewriter.Flags, rewriter.Notes);
    }

    internal sealed record RewriteResult(string Text, IReadOnlyList<LabConversionFlag> Flags, IReadOnlyList<LabConversionNote> Notes);

    private static readonly Dictionary<string, string> OperatorSpelling = new(StringComparer.Ordinal)
    {
        ["+"] = "+", ["-"] = "-", ["*"] = "*", ["/"] = "/", ["^"] = "^", ["="] = "=", ["<"] = "<", [">"] = ">",
        ["<="] = "<=", [">="] = ">=", ["!="] = "!=", ["×"] = "*", ["·"] = "*", ["÷"] = "/", ["−"] = "-", ["–"] = "-",
        ["≤"] = "<=", ["≥"] = ">=", ["≠"] = "!=", ["∞"] = "∞"
    };

    private sealed class Rewriter
    {
        private readonly string _source;
        private readonly List<LabBridgeToken> _tokens;
        private readonly LabNotation _from;
        private readonly LabNotation _to;
        private int _position;

        public List<LabConversionFlag> Flags { get; } = [];
        public List<LabConversionNote> Notes { get; } = [];

        public Rewriter(string source, LabNotation from, LabNotation to)
        {
            _source = source;
            _from = from;
            _to = to;
            _tokens = LabBridgeTokenizer.Read(source);
        }

        public string Run()
        {
            var text = Sequence();
            while (_position < _tokens.Count)
            {
                var stray = _tokens[_position++];
                Flag(stray, LabConversionFlagKind.Stray, string.Format(LabMessages.BridgeFlagStray.Text, stray.Text));
                text += stray.Text + Sequence();
            }

            return text;
        }

        private bool AtBreak() => _position < _tokens.Count && _tokens[_position].Kind == LabTokenKind.Symbol && _tokens[_position].Text is ")" or ",";

        private bool NextIsOpen() => _position + 1 < _tokens.Count && _tokens[_position + 1].Kind == LabTokenKind.Symbol && _tokens[_position + 1].Text == "(";

        private string Sequence()
        {
            var pieces = new List<string>();
            var unit = -1;
            while (_position < _tokens.Count && !AtBreak())
            {
                var token = _tokens[_position];
                switch (token.Kind)
                {
                    case LabTokenKind.Number:
                        _position++;
                        unit = Add(pieces, token.Text);
                        break;
                    case LabTokenKind.Word when NextIsOpen():
                        unit = Add(pieces, Call(token));
                        break;
                    case LabTokenKind.Word when IsEulerPower():
                        unit = Add(pieces, EulerPower());
                        break;
                    case LabTokenKind.Word:
                        _position++;
                        unit = Add(pieces, Word(token));
                        break;
                    default:
                        unit = Symbol(token, pieces, unit);
                        break;
                }
            }

            return string.Concat(pieces);
        }

        private bool IsEulerPower() => _from != LabNotation.Lab && _to == LabNotation.Lab
            && _tokens[_position].Text is "e" or "ℯ"
            && _position + 2 < _tokens.Count && _tokens[_position + 1].Text == "^" && _tokens[_position + 2].Text == "(";

        /// <summary>A calculator's e raised to a bracketed power is the lab's exp call, which keeps the two forms comparable.</summary>
        private string EulerPower()
        {
            var open = _tokens[_position + 2];
            _position += 3;
            var inner = Sequence();
            if (_position < _tokens.Count && _tokens[_position].Text == ")") _position++;
            else Flag(open, LabConversionFlagKind.Unbalanced, LabMessages.BridgeFlagUnbalanced.Text);
            return $"exp({inner})";
        }

        private static int Add(List<string> pieces, string text)
        {
            if (text.Length == 0) return pieces.Count;
            if (pieces.Count > 0 && pieces[^1].Length > 0 && IsWordChar(pieces[^1][^1]) && IsWordChar(text[0])) pieces.Add(" ");
            pieces.Add(text);
            return pieces.Count - 1;
        }

        private static bool IsWordChar(char c) => char.IsLetterOrDigit(c) || c == '_' || c == '.';

        private int Symbol(LabBridgeToken token, List<string> pieces, int unit)
        {
            switch (token.Text)
            {
                case "(":
                {
                    _position++;
                    var inner = Sequence();
                    if (_position < _tokens.Count && _tokens[_position].Text == ")") _position++;
                    else Flag(token, LabConversionFlagKind.Unbalanced, LabMessages.BridgeFlagUnbalanced.Text);
                    return Add(pieces, "(" + inner + ")");
                }
                case "√" when NextIsOpen():
                    return Add(pieces, Call(token));
                case "!":
                {
                    _position++;
                    if (unit < 0)
                    {
                        Flag(token, LabConversionFlagKind.Stray, string.Format(LabMessages.BridgeFlagStray.Text, token.Text));
                        return Add(pieces, "!");
                    }

                    var operand = string.Concat(pieces.Skip(unit));
                    pieces.RemoveRange(unit, pieces.Count - unit);
                    return Add(pieces, _to == LabNotation.Lab ? $"factorial({StripOuter(operand)})" : operand + "!");
                }
            }

            _position++;
            if (OperatorSpelling.TryGetValue(token.Text, out var spelling)) return Add(pieces, spelling);
            Flag(token, LabConversionFlagKind.UnsupportedSymbol, string.Format(LabMessages.BridgeFlagSymbol.Text, token.Text));
            return Add(pieces, token.Text);
        }

        private string Word(LabBridgeToken token)
        {
            if (token.Text.Equals("Ans", StringComparison.OrdinalIgnoreCase))
            {
                Flag(token, LabConversionFlagKind.UnsupportedSymbol, string.Format(LabMessages.BridgeFlagSymbol.Text, token.Text));
                return token.Text;
            }

            return LabBridgeConstants.Spell(token.Text, _to);
        }

        private string Call(LabBridgeToken name)
        {
            _position += 2;
            var arguments = new List<string>();
            while (true)
            {
                arguments.Add(Sequence());
                if (_position < _tokens.Count && _tokens[_position].Text == ",") { _position++; continue; }
                break;
            }

            if (arguments.Count == 1 && arguments[0].Length == 0) arguments.Clear();
            var closed = _position < _tokens.Count && _tokens[_position].Text == ")";
            var end = closed ? _tokens[_position].End : _tokens[Math.Min(_position, _tokens.Count) - 1].End;
            if (closed) _position++;
            var span = _source[name.Start..end];
            var written = name.Text + "(" + string.Join(",", arguments) + ")";
            if (!closed)
            {
                Flag(name, LabConversionFlagKind.Unbalanced, LabMessages.BridgeFlagUnbalanced.Text);
                return written;
            }

            var mapping = LabFunctionMappings.Find(name.Text, _from, arguments.Count);
            if (mapping is null && _from == LabNotation.Lab && name.Text.Equals("log", StringComparison.OrdinalIgnoreCase) && arguments.Count == 1)
                mapping = LabFunctionMappings.Find("log10", LabNotation.Lab, 1);
            if (mapping is null)
            {
                if (LabFunctionMappings.Knows(name.Text, _from))
                    FlagSpan(name.Start, end - name.Start, span, LabConversionFlagKind.ArgumentCount, string.Format(LabMessages.BridgeFlagArguments.Text, name.Text, arguments.Count));
                else
                    Flag(name, LabConversionFlagKind.UnknownFunction, string.Format(LabMessages.BridgeFlagUnknown.Text, name.Text));
                return written;
            }

            var target = mapping.NameFor(_to);
            if (target is null)
            {
                FlagSpan(name.Start, end - name.Start, span, LabConversionFlagKind.NoEquivalent, string.Format(LabMessages.BridgeFlagNoEquivalent.Text, name.Text, LabNotations.NameOf(_to).Text));
                return written;
            }

            if (arguments.Count == 2 && mapping.ReversedFor(_from) != mapping.ReversedFor(_to)) arguments.Reverse();
            Annotate(mapping, name, end, span, arguments.Count);
            return mapping.Style switch
            {
                LabMappingStyle.PowerOfE => _to == LabNotation.Lab ? $"exp({arguments[0]})" : $"e^({arguments[0]})",
                LabMappingStyle.Postfix => _to == LabNotation.Lab ? $"factorial({arguments[0]})" : IsSimple(arguments[0]) ? arguments[0] + "!" : $"({arguments[0]})!",
                _ => target + "(" + string.Join(",", arguments) + ")"
            };
        }

        private void Annotate(LabFunctionMapping mapping, LabBridgeToken name, int end, string span, int argumentCount)
        {
            var single = _from == LabNotation.Lab && name.Text.Equals("log", StringComparison.OrdinalIgnoreCase) && argumentCount == 1;
            if (single)
            {
                FlagSpan(name.Start, end - name.Start, span, LabConversionFlagKind.BehaviorDiffers, string.Format(LabMessages.BridgeFlagBehavior.Text, name.Text, LabMessages.MapNoteLogSingle.Text));
                return;
            }

            if (mapping.Note is null) return;
            if (mapping.Behavior == LabMappingBehavior.Differs)
                FlagSpan(name.Start, end - name.Start, span, LabConversionFlagKind.BehaviorDiffers, string.Format(LabMessages.BridgeFlagBehavior.Text, name.Text, mapping.Note.Text));
            else if (mapping.Behavior == LabMappingBehavior.Notice)
                Notes.Add(new(name.Start, end - name.Start, span, mapping.Note.Text));
        }

        private void Flag(LabBridgeToken token, LabConversionFlagKind kind, string reason) => FlagSpan(token.Start, token.Text.Length, token.Text, kind, reason);

        private void FlagSpan(int start, int length, string text, LabConversionFlagKind kind, string reason) => Flags.Add(new(start, length, text, kind, reason));

        private static bool IsSimple(string text) => text.Length > 0 && text.All(c => char.IsLetterOrDigit(c) || c == '.' || c == '_');

        private static string StripOuter(string operand)
        {
            if (operand.Length < 2 || operand[0] != '(' || operand[^1] != ')') return operand;
            var depth = 0;
            for (var i = 0; i < operand.Length; i++)
            {
                if (operand[i] == '(') depth++;
                else if (operand[i] == ')' && --depth == 0 && i < operand.Length - 1) return operand;
            }

            return operand[1..^1];
        }
    }
}

public enum LabTokenKind { Number, Word, Symbol }

/// <summary>A written token with its place in the text. The bridge, the diff view and the keystroke preview all read text this way.</summary>
public sealed record LabBridgeToken(LabTokenKind Kind, string Text, int Start)
{
    public int End => Start + Text.Length;
}

public static class LabBridgeTokenizer
{
    private static readonly string[] TwoCharacterSymbols = ["<=", ">=", "!=", ":=", "**"];

    public static List<LabBridgeToken> Read(string? text)
    {
        var tokens = new List<LabBridgeToken>();
        text ??= string.Empty;
        var i = 0;
        while (i < text.Length)
        {
            var c = text[i];
            if (char.IsWhiteSpace(c)) { i++; continue; }
            if (char.IsDigit(c) || (c == '.' && i + 1 < text.Length && char.IsDigit(text[i + 1])))
            {
                var start = i;
                while (i < text.Length && char.IsDigit(text[i])) i++;
                if (i < text.Length && text[i] == '.')
                {
                    i++;
                    while (i < text.Length && char.IsDigit(text[i])) i++;
                }

                tokens.Add(new(LabTokenKind.Number, text[start..i], start));
                continue;
            }

            if (char.IsLetter(c) && c != 'ᴇ')
            {
                var start = i++;
                while (i < text.Length && (char.IsLetterOrDigit(text[i]) || text[i] == '_') && text[i] != 'ᴇ') i++;
                if (i + 1 < text.Length && text[i] == '⁻' && text[i + 1] == '¹') i += 2;
                tokens.Add(new(LabTokenKind.Word, text[start..i], start));
                continue;
            }

            var pair = i + 1 < text.Length ? text.Substring(i, 2) : null;
            if (pair is not null && TwoCharacterSymbols.Contains(pair, StringComparer.Ordinal))
            {
                tokens.Add(new(LabTokenKind.Symbol, pair, i));
                i += 2;
                continue;
            }

            tokens.Add(new(LabTokenKind.Symbol, c.ToString(), i));
            i++;
        }

        return tokens;
    }
}

/// <summary>The named constants, which are spelled differently on each side. Anything else is a plain name and is left alone.</summary>
internal static class LabBridgeConstants
{
    private sealed record Constant(string Lab, string Ti, string Casio, string[] Readings);

    private static readonly Constant[] Constants =
    [
        new("pi", "π", "π", ["pi", "π"]),
        new("e", "ℯ", "e", ["e", "ℯ"]),
        new("i", "ⅈ", "i", ["i", "ⅈ"])
    ];

    public static string Spell(string word, LabNotation to)
    {
        foreach (var constant in Constants)
        {
            if (!constant.Readings.Any(reading => reading.Length == 1 ? reading == word : reading.Equals(word, StringComparison.OrdinalIgnoreCase))) continue;
            return to switch
            {
                LabNotation.Lab => constant.Lab,
                LabNotation.TiNspire => constant.Ti,
                _ => constant.Casio
            };
        }

        return word;
    }
}

/// <summary>The calculator the person writes for. A preference only; it never changes how anything is evaluated.</summary>
public sealed class LabCalculatorModeStore
{
    private readonly string _path;
    private readonly AtomicFileStore _files = new();

    public LabCalculatorModeStore(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
    }

    public static LabNotation Default => LabNotation.TiNspire;

    public LabNotation Load()
    {
        try
        {
            if (!File.Exists(_path)) return Default;
            var stored = JsonSerializer.Deserialize<StoredMode>(File.ReadAllText(_path));
            return stored is not null && LabNotations.IsCalculator(stored.Mode) && Enum.IsDefined(stored.Mode) ? stored.Mode : Default;
        }
        catch (Exception exception) when (exception is JsonException or IOException or UnauthorizedAccessException)
        {
            return Default;
        }
    }

    public void Save(LabNotation mode)
    {
        if (!Enum.IsDefined(mode) || !LabNotations.IsCalculator(mode)) throw new ArgumentOutOfRangeException(nameof(mode));
        _files.Save(_path, JsonSerializer.Serialize(new StoredMode(mode)));
    }

    private sealed record StoredMode(LabNotation Mode);
}
