using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Multivariable;

/// <summary>How a point evaluation of a multivariable function ended.</summary>
public enum PointEvaluationStatus { Exact, Approximate, OutsideDomain, Undefined, ArityMismatch }

/// <summary>The value of a function at one point. The exact form is present only when it simplified to a closed form.</summary>
public sealed record PointEvaluation(PointEvaluationStatus Status, ExpressionNode? Exact, double? Approximate, string? Diagnostic = null)
{
    public bool IsDefined => Status is PointEvaluationStatus.Exact or PointEvaluationStatus.Approximate;
}

/// <summary>
/// A scalar function of two or more ordered variables. The variable order is part of the identity: it is kept by the canonical text, by the
/// serialized form and by every handoff to graphing.
/// </summary>
public sealed record MultivariableFunction
{
    public MultivariableFunction(ImmutableArray<string> variables, ExpressionNode body, ImmutableArray<ExpressionNode> restrictions = default,
        ImmutableArray<string> assumptions = default, string? name = null)
    {
        ArgumentNullException.ThrowIfNull(body);
        if (variables.IsDefaultOrEmpty) throw new ArgumentException("A function needs at least one variable.", nameof(variables));
        if (variables.Distinct(StringComparer.Ordinal).Count() != variables.Length) throw new ArgumentException("Variable names must be distinct.", nameof(variables));
        if (variables.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Variable names must not be blank.", nameof(variables));
        Variables = variables;
        Body = body;
        Restrictions = restrictions.IsDefault ? [] : restrictions;
        Assumptions = assumptions.IsDefault ? [] : assumptions;
        Name = name;
    }

    public ImmutableArray<string> Variables { get; }
    public ExpressionNode Body { get; }

    /// <summary>Explicit region restrictions as inequality or equation expressions over the variables.</summary>
    public ImmutableArray<ExpressionNode> Restrictions { get; }
    public ImmutableArray<string> Assumptions { get; }
    public string? Name { get; }
    public int Arity => Variables.Length;

    /// <summary>Free symbols of the body that are not bound variables, treated as parameters.</summary>
    public ImmutableArray<string> Parameters
        => [.. Ex.FreeSymbols(Body).Where(symbol => !Variables.Contains(symbol, StringComparer.Ordinal))];

    public static MultivariableFunction Parse(string text, params string[] variables)
    {
        var parsed = new MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is null) throw new ArgumentException("The expression could not be parsed: " + text, nameof(text));
        return new([.. variables], parsed.Expression);
    }

    /// <summary>The canonical text, which includes the ordered variable list so that reordering the variables changes the identity.</summary>
    public string CanonicalText => "f(" + string.Join(",", Variables) + ")=" + Body.CanonicalForm
        + (Restrictions.Length == 0 ? "" : "|" + string.Join(";", Restrictions.Select(static r => r.CanonicalForm)));

    public MultivariableFunction WithBody(ExpressionNode body) => new(Variables, body, Restrictions, Assumptions, Name);

    public MultivariableDomain Domain => MultivariableDomainAnalyzer.Analyze(this);

    /// <summary>Evaluates at exact coordinates. The result is exact only when substitution and simplification reach a closed form.</summary>
    public PointEvaluation EvaluateExact(IReadOnlyList<ExpressionNode> point)
    {
        if (point.Count != Arity) return new(PointEvaluationStatus.ArityMismatch, null, null, "The function has " + Arity + " variables but " + point.Count + " coordinates were given.");
        var numeric = ToDoubles(point);
        if (numeric is not null && Domain.Contains(numeric) == DomainMembership.Outside)
            return new(PointEvaluationStatus.OutsideDomain, null, null, "The point lies outside the domain.");
        var substituted = Body;
        for (var i = 0; i < Arity; i++) substituted = Ex.Substitute(substituted, Variables[i], point[i]);
        var simplified = Ex.SimplifyKeeping(substituted, []);
        if (!Ex.FreeSymbols(simplified).Any() && simplified.TraversePreOrder().All(static n => n is not FunctionExpression { Name: "undefined" }))
        {
            if (numeric is not null && TryCompile(out var compiled) && double.IsFinite(compiled(numeric)))
                return new(PointEvaluationStatus.Exact, simplified, compiled(numeric));
        }
        if (numeric is not null) return EvaluateApproximate(numeric);
        return new(PointEvaluationStatus.Undefined, null, null, "The value is not a closed form at this point.");
    }

    public PointEvaluation EvaluateApproximate(IReadOnlyList<double> point)
    {
        if (point.Count != Arity) return new(PointEvaluationStatus.ArityMismatch, null, null, "The function has " + Arity + " variables but " + point.Count + " coordinates were given.");
        if (Domain.Contains(point) == DomainMembership.Outside) return new(PointEvaluationStatus.OutsideDomain, null, null, "The point lies outside the domain.");
        if (!TryCompile(out var compiled)) return new(PointEvaluationStatus.Undefined, null, null, "The expression cannot be evaluated numerically.");
        var value = compiled([.. point]);
        return double.IsFinite(value)
            ? new(PointEvaluationStatus.Approximate, null, value)
            : new(PointEvaluationStatus.Undefined, null, null, "The value is not a finite real number at this point.");
    }

    internal bool TryCompile(out Func<double[], double> function) => DoubleFunction.TryCompileN(Body, Variables, out function);

    private static double[]? ToDoubles(IReadOnlyList<ExpressionNode> point)
    {
        var values = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var f, out _)) return null;
            values[i] = f(0);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }

    /// <summary>A text form that survives a round trip and keeps the variable order.</summary>
    public string Serialize() => string.Join(",", Variables) + "→" + ExpressionSourceSerializer.Serialize(Body);

    public static MultivariableFunction? Deserialize(string text)
    {
        var split = text.Split('→', 2);
        if (split.Length != 2) return null;
        var variables = split[0].Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        var parsed = new MathExpressionParser().Parse(split[1]);
        return variables.Length == 0 || !parsed.IsSuccess || parsed.Expression is null ? null : new([.. variables], parsed.Expression);
    }

    internal static string Format(double value) => value.ToString("R", CultureInfo.InvariantCulture);
}
