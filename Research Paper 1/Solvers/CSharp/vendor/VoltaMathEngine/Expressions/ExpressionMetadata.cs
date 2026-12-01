namespace VoltaMathEngine.Expressions;

public sealed record ExpressionMetadata(string SourceText, int SourceStart, int SourceLength, string Origin = "parser");
public sealed class NamedConstantExpression : ExpressionNode
{
    public NamedConstantExpression(string name, string canonicalValue) : base(ExpressionNodeKind.Symbol, System.Collections.Immutable.ImmutableArray<ExpressionNode>.Empty) { Name = name; CanonicalValue = canonicalValue; }
    public string Name { get; }
    public string CanonicalValue { get; }
    public string ConstantName => Name;
    protected override void AppendCanonicalForm(System.Text.StringBuilder builder) => builder.Append("constant(").Append(Name).Append(';').Append(CanonicalValue).Append(')');
}
