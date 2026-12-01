using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Expressions;

public enum ExpressionNodeKind { Literal, Symbol, UnaryOperator, BinaryOperator, Function, Composite, Bound, Piecewise, Matrix, Extension }
public enum LiteralKind { Integer, Decimal, Boolean, Text }

/// <summary>Immutable, UI-independent expression tree for deterministic mathematical paths.</summary>
public abstract class ExpressionNode : IEquatable<ExpressionNode>
{
    protected ExpressionNode(ExpressionNodeKind kind, ImmutableArray<ExpressionNode> children)
    {
        if (children.Any(static child => child is null)) throw new ArgumentException("Children cannot contain null values.", nameof(children));
        Kind = kind;
        Children = children;
    }

    public ExpressionNodeKind Kind { get; }
    public ImmutableArray<ExpressionNode> Children { get; }
    /// <summary>
    /// Built into one buffer, so a long chain such as a sum of many terms costs its length rather than its square:
    /// interpolating each child's finished string would copy the whole subtree again at every level.
    /// </summary>
    public string CanonicalForm
    {
        get
        {
            var builder = new StringBuilder();
            AppendCanonicalForm(builder);
            return builder.ToString();
        }
    }

    /// <summary>One explicit stack: nested iterators would pass every node up through each ancestor's enumerator, which is quadratic on a deep tree.</summary>
    public IEnumerable<ExpressionNode> TraversePreOrder()
    {
        var pending = new Stack<ExpressionNode>();
        pending.Push(this);
        while (pending.Count > 0)
        {
            var node = pending.Pop();
            yield return node;
            for (var index = node.Children.Length - 1; index >= 0; index--) pending.Push(node.Children[index]);
        }
    }

    public bool Equals(ExpressionNode? other) => other is not null && CanonicalForm == other.CanonicalForm;
    public override bool Equals(object? obj) => obj is ExpressionNode other && Equals(other);
    public override int GetHashCode() => StringComparer.Ordinal.GetHashCode(CanonicalForm);
    public override string ToString() => CanonicalForm;
    protected abstract void AppendCanonicalForm(StringBuilder builder);

    /// <summary>Lets a derived node append another node, whose protected member it cannot call directly.</summary>
    protected static void AppendCanonical(StringBuilder builder, ExpressionNode node) => node.AppendCanonicalForm(builder);

    /// <summary>Appends the members' canonical forms separated by commas.</summary>
    protected static void AppendJoined(StringBuilder builder, IEnumerable<ExpressionNode> members)
    {
        var first = true;
        foreach (var member in members)
        {
            if (!first) builder.Append(',');
            member.AppendCanonicalForm(builder);
            first = false;
        }
    }

    protected static string Token(string? value, string parameterName, string description)
    {
        if (string.IsNullOrWhiteSpace(value) || value.Trim() != value || value.Any(char.IsWhiteSpace))
            throw new ArgumentException($"{description} must be a non-empty token without whitespace.", parameterName);
        return value;
    }

    protected static string Identifier(string? value, string parameterName, string description)
    {
        var identifier = Token(value, parameterName, description);
        if (!char.IsLetter(identifier[0]) || HasInvalidIdentifierCharacter(identifier))
            throw new ArgumentException($"{description} must start with a letter and contain only letters, digits, or underscores.", parameterName);
        return identifier;
    }

    // A grouped subscript such as B_(t-1) is carried inside the name, so after the first underscore a sign is allowed.
    private static bool HasInvalidIdentifierCharacter(string identifier)
    {
        var underscore = identifier.IndexOf('_');
        for (var i = 0; i < identifier.Length; i++)
            if (!char.IsLetterOrDigit(identifier[i]) && identifier[i] != '_' && !(underscore >= 0 && i > underscore && identifier[i] is '+' or '-'))
                return true;
        return false;
    }

    protected static string Quote(string value)
    {
        var builder = new StringBuilder(value.Length + 2).Append('"');
        foreach (var character in value)
            builder.Append(character switch { '\\' => "\\\\", '"' => "\\\"", '\n' => "\\n", '\r' => "\\r", '\t' => "\\t", _ => character.ToString() });
        return builder.Append('"').ToString();
    }
}

/// <summary>Represents a typed scalar value. Use the named factories to preserve its literal kind.</summary>
public sealed class LiteralExpression : ExpressionNode
{
    private LiteralExpression(LiteralKind kind, string value) : base(ExpressionNodeKind.Literal, ImmutableArray<ExpressionNode>.Empty)
    { LiteralKind = kind; Value = value; }

    public LiteralKind LiteralKind { get; }
    public string Value { get; }
    public static LiteralExpression Integer(BigInteger value) => new(LiteralKind.Integer, value.ToString(CultureInfo.InvariantCulture));
    public static LiteralExpression Decimal(decimal value) => new(LiteralKind.Decimal, value.ToString("G29", CultureInfo.InvariantCulture));
    public static LiteralExpression Boolean(bool value) => new(LiteralKind.Boolean, value ? "true" : "false");
    public static LiteralExpression Text(string value) => new(LiteralKind.Text, value ?? throw new ArgumentNullException(nameof(value)));
    protected override void AppendCanonicalForm(StringBuilder builder) => builder.Append(LiteralKind switch
    {
        LiteralKind.Integer => $"integer({Value})",
        LiteralKind.Decimal => $"decimal({Value})",
        LiteralKind.Boolean => $"boolean({Value})",
        LiteralKind.Text => $"text({Quote(Value)})",
        _ => throw new InvalidOperationException("Unknown literal kind.")
    });
}

/// <summary>Preserves a previously evaluated typed value when it is reused in a later expression.</summary>
public sealed class NumericValueExpression : ExpressionNode
{
    public NumericValueExpression(NumericValue value) : base(ExpressionNodeKind.Literal, ImmutableArray<ExpressionNode>.Empty)
        => Value = value ?? throw new ArgumentNullException(nameof(value));

    public NumericValue Value { get; }
    protected override void AppendCanonicalForm(StringBuilder builder) => builder.Append($"numeric({Value.Kind.ToString().ToLowerInvariant()},{Value})");
}

/// <summary>Represents a named variable or mathematical constant without assigning a value.</summary>
public sealed class SymbolExpression : ExpressionNode
{
    public SymbolExpression(string name) : base(ExpressionNodeKind.Symbol, ImmutableArray<ExpressionNode>.Empty)
        => Name = Identifier(name, nameof(name), "Symbol name");
    public string Name { get; }
    protected override void AppendCanonicalForm(StringBuilder builder) => builder.Append("symbol(").Append(Name).Append(')');
}

/// <summary>Represents one explicit operator applied to exactly one operand.</summary>
public sealed class UnaryExpression : ExpressionNode
{
    public UnaryExpression(string operatorToken, ExpressionNode operand)
        : base(ExpressionNodeKind.UnaryOperator, ImmutableArray.Create(operand ?? throw new ArgumentNullException(nameof(operand))))
        => Operator = Token(operatorToken, nameof(operatorToken), "Unary operator");
    public string Operator { get; }
    public ExpressionNode Operand => Children[0];
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("unary(").Append(Quote(Operator)).Append(',');
        AppendCanonical(builder, Operand);
        builder.Append(')');
    }
}

/// <summary>Represents one explicit operator applied to ordered left and right operands.</summary>
public sealed class BinaryExpression : ExpressionNode
{
    public BinaryExpression(string operatorToken, ExpressionNode left, ExpressionNode right)
        : base(ExpressionNodeKind.BinaryOperator, ImmutableArray.Create(left ?? throw new ArgumentNullException(nameof(left)), right ?? throw new ArgumentNullException(nameof(right))))
        => Operator = Token(operatorToken, nameof(operatorToken), "Binary operator");
    public string Operator { get; }
    public ExpressionNode Left => Children[0];
    public ExpressionNode Right => Children[1];
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("binary(").Append(Quote(Operator)).Append(',');
        AppendCanonical(builder, Left);
        builder.Append(',');
        AppendCanonical(builder, Right);
        builder.Append(')');
    }
}

/// <summary>Represents a named function call with one or more ordered arguments.</summary>
public sealed class FunctionExpression : ExpressionNode
{
    public FunctionExpression(string name, IEnumerable<ExpressionNode> arguments)
        : base(ExpressionNodeKind.Function, ArgumentsCopy(arguments))
        => Name = Identifier(name, nameof(name), "Function name");
    public string Name { get; }
    public ImmutableArray<ExpressionNode> Arguments => Children;
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("function(").Append(Name).Append(';');
        AppendJoined(builder, Children);
        builder.Append(')');
    }
    private static ImmutableArray<ExpressionNode> ArgumentsCopy(IEnumerable<ExpressionNode> arguments)
    {
        if (arguments is null) throw new ArgumentNullException(nameof(arguments));
        var copy = arguments.ToImmutableArray();
        if (copy.IsDefaultOrEmpty) throw new ArgumentException("A function must have at least one argument.", nameof(arguments));
        return copy;
    }
}

/// <summary>Represents an ordered, non-empty collection of expression members.</summary>
public sealed class CompositeExpression : ExpressionNode
{
    public CompositeExpression(IEnumerable<ExpressionNode> members) : base(ExpressionNodeKind.Composite, MembersCopy(members)) { }
    public ImmutableArray<ExpressionNode> Members => Children;
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("composite(");
        AppendJoined(builder, Children);
        builder.Append(')');
    }
    private static ImmutableArray<ExpressionNode> MembersCopy(IEnumerable<ExpressionNode> members)
    {
        if (members is null) throw new ArgumentNullException(nameof(members));
        var copy = members.ToImmutableArray();
        if (copy.IsDefaultOrEmpty) throw new ArgumentException("A composite must contain at least one member.", nameof(members));
        return copy;
    }
}

/// <summary>Represents a lexical binder such as a summation or product variable.</summary>
public sealed class BoundExpression : ExpressionNode
{
    public BoundExpression(string binderKind, string binderName, ExpressionNode body, ExpressionNode? lower = null, ExpressionNode? upper = null)
        : base(ExpressionNodeKind.Bound, BuildChildren(body, lower, upper))
    {
        BinderKind = Token(binderKind, nameof(binderKind), "Binder kind");
        BinderName = Identifier(binderName, nameof(binderName), "Binder name");
    }
    public string BinderKind { get; }
    public string BinderName { get; }
    public ExpressionNode Body => Children[0];
    /// <summary>Lower limit; it is evaluated outside the binder, so the bound name does not scope over it.</summary>
    public ExpressionNode? Lower => Children.Length == 3 ? Children[1] : null;
    /// <summary>Upper limit; it is evaluated outside the binder, so the bound name does not scope over it.</summary>
    public ExpressionNode? Upper => Children.Length == 3 ? Children[2] : null;
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("bound(").Append(BinderKind).Append(',').Append(BinderName).Append(';');
        AppendCanonical(builder, Body);
        if (Lower is not null)
        {
            builder.Append('|');
            AppendCanonical(builder, Lower);
            builder.Append('|');
            AppendCanonical(builder, Upper!);
        }
        builder.Append(')');
    }

    private static ImmutableArray<ExpressionNode> BuildChildren(ExpressionNode body, ExpressionNode? lower, ExpressionNode? upper)
    {
        ArgumentNullException.ThrowIfNull(body);
        if (lower is null != upper is null) throw new ArgumentException("A bounded binder requires both a lower and an upper limit.");
        return lower is null ? ImmutableArray.Create(body) : ImmutableArray.Create(body, lower, upper!);
    }
}

/// <summary>A rectangular grid of entries stored row-major; the dimensions are part of the canonical form.</summary>
public sealed class MatrixExpression : ExpressionNode
{
    public const int MaxDimension = 16;

    public MatrixExpression(int rows, int columns, IEnumerable<ExpressionNode> entries)
        : base(ExpressionNodeKind.Matrix, EntriesCopy(rows, columns, entries))
    {
        Rows = rows;
        Columns = columns;
    }

    public int Rows { get; }
    public int Columns { get; }
    public ExpressionNode this[int row, int column] => Children[row * Columns + column];
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append($"matrix({Rows}x{Columns};");
        AppendJoined(builder, Children);
        builder.Append(')');
    }

    private static ImmutableArray<ExpressionNode> EntriesCopy(int rows, int columns, IEnumerable<ExpressionNode> entries)
    {
        if (rows < 1 || columns < 1 || rows > MaxDimension || columns > MaxDimension)
            throw new ArgumentException($"A matrix must have between 1 and {MaxDimension} rows and columns.");
        var copy = (entries ?? throw new ArgumentNullException(nameof(entries))).ToImmutableArray();
        if (copy.Length != rows * columns) throw new ArgumentException("A matrix must have exactly rows × columns entries.", nameof(entries));
        return copy;
    }
}

/// <summary>Ordered mathematical branches. Conditions and values remain expression nodes so every consumer can preserve them.</summary>
public sealed class PiecewiseExpression : ExpressionNode
{
    public sealed record Branch
    {
        public Branch(ExpressionNode condition, ExpressionNode value)
        {
            Condition = condition ?? throw new ArgumentNullException(nameof(condition));
            Value = value ?? throw new ArgumentNullException(nameof(value));
        }
        public ExpressionNode Condition { get; }
        public ExpressionNode Value { get; }
    }

    public PiecewiseExpression(IEnumerable<Branch> branches, ExpressionNode? otherwise = null)
        : base(ExpressionNodeKind.Piecewise, BuildChildren(branches, otherwise))
    {
        var copy = branches?.ToImmutableArray() ?? throw new ArgumentNullException(nameof(branches));
        if (copy.IsDefaultOrEmpty) throw new ArgumentException("A piecewise expression requires at least one branch.", nameof(branches));
        Branches = copy;
        Otherwise = otherwise;
    }

    public ImmutableArray<Branch> Branches { get; }
    public ExpressionNode? Otherwise { get; }
    protected override void AppendCanonicalForm(StringBuilder builder)
    {
        builder.Append("piecewise(");
        for (var index = 0; index < Branches.Length; index++)
        {
            if (index > 0) builder.Append(',');
            builder.Append('[');
            AppendCanonical(builder, Branches[index].Condition);
            builder.Append('?');
            AppendCanonical(builder, Branches[index].Value);
            builder.Append(']');
        }
        if (Otherwise is not null)
        {
            builder.Append(",otherwise:");
            AppendCanonical(builder, Otherwise);
        }
        builder.Append(')');
    }

    private static ImmutableArray<ExpressionNode> BuildChildren(IEnumerable<Branch> branches, ExpressionNode? otherwise)
    {
        if (branches is null) throw new ArgumentNullException(nameof(branches));
        var copy = branches.ToImmutableArray();
        if (copy.IsDefaultOrEmpty) throw new ArgumentException("A piecewise expression requires at least one branch.", nameof(branches));
        return copy.SelectMany(branch => new[] { branch.Condition, branch.Value }).Concat(otherwise is null ? [] : [otherwise]).ToImmutableArray();
    }
}
