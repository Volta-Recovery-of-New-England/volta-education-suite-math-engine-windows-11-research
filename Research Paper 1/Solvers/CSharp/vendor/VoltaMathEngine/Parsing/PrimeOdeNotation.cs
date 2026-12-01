using System.Text;
using System.Text.RegularExpressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Parsing;

/// <summary>
/// Reads an ordinary differential equation written with prime notation, such as y' + 2y = e^-x, y(0) = 1 or y'' + y = 0, as the
/// matching ode call (odelinear, odesepsolve, odeconst, odeundet). Only the typed form is translated; the solving stays in the
/// differential equation module. When the equation is outside what those solvers take, the reason is returned instead of a guess.
/// </summary>
public static partial class PrimeOdeNotation
{
    private const string DerivativeSuffix = "_prime";

    [GeneratedRegex(@"(?<name>[A-Za-z][A-Za-z0-9]*)(?<primes>['’′]+)", RegexOptions.CultureInvariant)]
    private static partial Regex Primed();

    public static bool HasPrime(string text)
    {
        foreach (var c in text) if (c is '\'' or '’' or '′') return true;
        return DoublePrimes(text).Contains('\'', StringComparison.Ordinal);
    }

    [GeneratedRegex(@"(?<![A-Za-z_])[a-z]{2,4}(?![A-Za-z0-9_(])", RegexOptions.CultureInvariant)]
    private static partial Regex LetterRun();

    /// <summary>In an equation about y', a run of single letters that holds y, such as the xy of y' = xy, is the product x times y and not a variable called xy.</summary>
    private static string SplitProducts(string text, string typed)
    {
        var dependents = Primed().Matches(typed).Select(static match => match.Groups["name"].Value).Where(static name => name.Length == 1 && char.IsAsciiLetterLower(name[0])).Select(static name => name[0]).ToHashSet();
        if (dependents.Count == 0) return text;
        return LetterRun().Replace(text, match => match.Value.Any(dependents.Contains) ? string.Join("*", match.Value.Select(static c => c.ToString())) : match.Value);
    }

    /// <summary>A double quote straight after a letter, outside any quoted text, is the double prime of y".</summary>
    private static string DoublePrimes(string text)
    {
        if (!text.Contains('"', StringComparison.Ordinal)) return text;
        var builder = new StringBuilder();
        var quotes = 0;
        for (var i = 0; i < text.Length; i++)
        {
            if (quotes % 2 == 1 && text[i] == '\\' && i + 1 < text.Length) { builder.Append(text[i]).Append(text[++i]); continue; }
            if (text[i] == '"' && quotes % 2 == 0 && i > 0 && char.IsLetter(text[i - 1])) { builder.Append("''"); continue; }
            if (text[i] == '"') quotes++;
            builder.Append(text[i]);
        }
        return builder.ToString();
    }

    /// <summary>The rewritten input, the input unchanged when it has no prime, or null with <paramref name="diagnostic"/> when the prime form cannot be solved.</summary>
    public static string? Rewrite(string text, out string? diagnostic)
    {
        diagnostic = null;
        if (!HasPrime(text)) return text;
        var normal = DoublePrimes(text);
        var symbolic = SplitProducts(Primed().Replace(normal, match => match.Groups["name"].Value + DerivativeSuffix + match.Groups["primes"].Length.ToString(System.Globalization.CultureInfo.InvariantCulture)), normal);
        // A prime that is not on a name is left behind by the rewrite, and parsing it again would rewrite it again without end.
        if (HasPrime(symbolic)) { diagnostic = "A prime must follow a variable name, as in y' or y''."; return null; }
        var clauses = SplitClauses(symbolic);
        var parser = new MathExpressionParser();
        var parsed = new List<(string Source, ExpressionNode Node)>();
        foreach (var clause in clauses)
        {
            var result = parser.Parse(clause);
            if (result.Expression is null) { diagnostic = result.Diagnostic ?? "The differential equation could not be read."; return null; }
            parsed.Add((clause, result.Expression));
        }
        return Build(parsed, out diagnostic);
    }

    /// <summary>The equation as it was typed, with y' and y'' read as derivatives, for showing back to the person; the conditions are the clauses that fix the constants.</summary>
    public sealed record PrimeStatement(ExpressionNode Equation, string Dependent, IReadOnlyList<string> Conditions);

    public static PrimeStatement? Statement(string text)
    {
        if (!HasPrime(text)) return null;
        var normal = DoublePrimes(text);
        var typed = SplitClauses(normal);
        var replaced = SplitProducts(Primed().Replace(normal, match => match.Groups["name"].Value + DerivativeSuffix + match.Groups["primes"].Length.ToString(System.Globalization.CultureInfo.InvariantCulture)), normal);
        if (HasPrime(replaced)) return null;
        var clauses = SplitClauses(replaced);
        var parser = new MathExpressionParser();
        ExpressionNode? equation = null;
        var conditions = new List<string>();
        for (var index = 0; index < clauses.Count; index++)
        {
            if (parser.Parse(clauses[index]).Expression is not { } node) return null;
            if (node is BinaryExpression { Operator: "=", Left: FunctionExpression { Arguments.Length: 1 } } condition && Ex.FreeSymbols(condition.Right).Count == 0) { conditions.Add(typed[index].Trim()); continue; }
            if (equation is not null) return null;
            equation = node;
        }
        if (equation is null) return null;
        var derivatives = equation.TraversePreOrder().OfType<SymbolExpression>().Where(static symbol => IsDerivativeSymbol(symbol.Name, out _, out _)).Select(static symbol => symbol.Name).Distinct().ToList();
        if (derivatives.Count == 0) return null;
        IsDerivativeSymbol(derivatives[0], out var dependent, out _);
        var independent = Ex.FreeSymbols(equation).FirstOrDefault(name => name != dependent && !derivatives.Contains(name)) ?? "x";
        var mappings = derivatives.Select(name =>
        {
            IsDerivativeSymbol(name, out _, out var order);
            ExpressionNode[] arguments = order == 1 ? [Ex.Sym(dependent), Ex.Sym(independent)] : [Ex.Sym(dependent), Ex.Sym(independent), Ex.Int(order)];
            return new KeyValuePair<string, ExpressionNode>(name, new FunctionExpression("diff", arguments));
        }).ToArray();
        var shown = VoltaMathEngine.Symbolics.SubstitutionService.Apply(equation, mappings);
        return shown.IsSuccess && shown.Expression is { } given ? new PrimeStatement(given, dependent, conditions) : null;
    }

    private static List<string> SplitClauses(string text)
    {
        var clauses = new List<string>();
        var depth = 0;
        var current = new StringBuilder();
        foreach (var c in text)
        {
            if (c is '(' or '[') depth++;
            else if (c is ')' or ']') depth--;
            if (depth == 0 && c is ',' or ';') { clauses.Add(current.ToString()); current.Clear(); continue; }
            current.Append(c);
        }
        clauses.Add(current.ToString());
        return [.. clauses.Where(static clause => !string.IsNullOrWhiteSpace(clause))];
    }

    private static bool IsDerivativeSymbol(string name, out string baseName, out int order)
    {
        baseName = ""; order = 0;
        var cut = name.LastIndexOf(DerivativeSuffix, StringComparison.Ordinal);
        if (cut <= 0 || !int.TryParse(name.AsSpan(cut + DerivativeSuffix.Length), out order)) return false;
        baseName = name[..cut];
        return true;
    }

    private static string? Build(List<(string Source, ExpressionNode Node)> clauses, out string? diagnostic)
    {
        diagnostic = null;
        ExpressionNode? equation = null;
        var conditions = new List<(int Order, ExpressionNode Point, ExpressionNode Value)>();
        string? dependent = null;
        var maxOrder = 0;
        foreach (var (_, node) in clauses)
        {
            if (node is BinaryExpression { Operator: "=", Left: FunctionExpression { Arguments.Length: 1 } call } condition
                && Ex.FreeSymbols(condition.Right).Count == 0 && Ex.FreeSymbols(call.Arguments[0]).Count == 0)
            {
                var conditionBase = call.Name;
                var conditionOrder = 0;
                if (IsDerivativeSymbol(call.Name, out var derivativeBase, out var derivativeOrder)) (conditionBase, conditionOrder) = (derivativeBase, derivativeOrder);
                dependent ??= conditionBase;
                if (dependent != conditionBase) { diagnostic = $"The initial condition is for {conditionBase} but the equation is for {dependent}."; return null; }
                conditions.Add((conditionOrder, call.Arguments[0], condition.Right));
                continue;
            }
            if (equation is not null) { diagnostic = "Give one differential equation, then any initial conditions such as y(0)=1 separated by commas."; return null; }
            equation = node;
            foreach (var symbol in node.TraversePreOrder().OfType<SymbolExpression>())
            {
                if (!IsDerivativeSymbol(symbol.Name, out var symbolBase, out var symbolOrder)) continue;
                dependent ??= symbolBase;
                if (dependent != symbolBase) { diagnostic = $"Use one dependent variable. Found {dependent} and {symbolBase}."; return null; }
                maxOrder = Math.Max(maxOrder, symbolOrder);
            }
        }
        if (equation is not BinaryExpression { Operator: "=" } relation || dependent is null || maxOrder == 0)
        {
            diagnostic = "Write the differential equation with an equals sign, for example y' + 2y = e^-x.";
            return null;
        }
        if (maxOrder > DifferentialEquations.HigherOrderSolvers.MaxNthOrder) { diagnostic = $"Prime notation is read up to order {DifferentialEquations.HigherOrderSolvers.MaxNthOrder}. A derivative of order {maxOrder} is not solved yet."; return null; }
        var y = dependent;
        var derivatives = Enumerable.Range(1, maxOrder).Select(order => y + DerivativeSuffix + order).ToArray();
        var others = Ex.FreeSymbols(relation).Where(s => s != y && !derivatives.Contains(s)).ToList();
        if (others.Count > 1) { diagnostic = $"The equation has more than one independent variable ({string.Join(", ", others)}). Only ordinary differential equations are solved."; return null; }
        var x = others.Count == 1 ? others[0] : "x";
        if (x == y) { diagnostic = "The dependent and independent variable must differ."; return null; }
        var residual = Ex.Sub(relation.Left, relation.Right);
        var xs = Ex.Sym(x);
        return maxOrder switch
        {
            1 => FirstOrder(residual, x, y, xs, conditions, out diagnostic),
            2 => SecondOrder(residual, x, y, xs, conditions, out diagnostic),
            _ => HigherOrder(residual, x, y, maxOrder, conditions, out diagnostic)
        };
    }

    private static string Source(ExpressionNode node) => ExpressionSourceSerializer.Serialize(Clean(Ex.SimplifyKeeping(node, [])));

    /// <summary>Removes the leftovers of substituting zero: 0 - a becomes -a, and a doubled minus sign cancels.</summary>
    private static ExpressionNode Clean(ExpressionNode node)
    {
        if (node.Children.Length == 0) return node;
        var kids = node.Children.Select(Clean).ToArray();
        return node switch
        {
            BinaryExpression { Operator: "-" } when Ex.IsZero(kids[0]) => kids[1] is UnaryExpression { Operator: "-" } inner ? inner.Operand : new UnaryExpression("-", kids[1]),
            BinaryExpression b => new BinaryExpression(b.Operator, kids[0], kids[1]),
            UnaryExpression { Operator: "-" } when kids[0] is UnaryExpression { Operator: "-" } inner => inner.Operand,
            UnaryExpression u => new UnaryExpression(u.Operator, kids[0]),
            FunctionExpression f => new FunctionExpression(f.Name, kids),
            _ => node
        };
    }

    private static ExpressionNode Zero(ExpressionNode node, string name) => Ex.Substitute(node, name, Ex.Int(0));

    private static string? FirstOrder(ExpressionNode residual, string x, string y, ExpressionNode xs, List<(int Order, ExpressionNode Point, ExpressionNode Value)> conditions, out string? diagnostic)
    {
        diagnostic = null;
        var yp = y + DerivativeSuffix + "1";
        if (conditions.Any(static c => c.Order != 0) || conditions.Count > 1) { diagnostic = $"A first order equation takes one initial condition, written {y}(x0)=value."; return null; }
        var a = DifferentialEquations.OdeOperations.Simplify(DifferentialEquations.OdeOperations.Diff(residual, yp) ?? Ex.Int(0));
        if (!Ex.Mentions(residual, yp) || Ex.Mentions(a, yp) || Ex.IsZero(a)) { diagnostic = $"The equation must be of the first degree in {y}', for example {y}' = f(x, {y})."; return null; }
        var rest = Zero(residual, yp);
        var f = Ex.SimplifyKeeping(Ex.Neg(Ex.Div(rest, a)), []);
        if (Ex.Mentions(f, yp)) { diagnostic = $"The equation must be of the first degree in {y}'."; return null; }
        var tail = conditions.Count == 1 ? $",{Source(conditions[0].Point)},{Source(conditions[0].Value)}" : "";
        var slopeInY = DifferentialEquations.OdeOperations.Diff(f, y);
        if (slopeInY is not null && !Ex.Mentions(DifferentialEquations.OdeOperations.Simplify(slopeInY), y))
        {
            var p = Ex.Neg(slopeInY);
            var q = Zero(f, y);
            return $"odelinear({Source(p)},{Source(q)},{x}{tail})";
        }
        if (TrySeparate(f, x, y, out var g, out var h)) return $"odesepsolve({Source(g)},{Source(h)},{x},{y}{tail})";
        return $"odeclassify({Source(f)},{x},{y})";
    }

    /// <summary>Splits f(x, y) into g(x) * h(y) by sorting the factors of a product or quotient; false when one factor mixes the variables.</summary>
    private static bool TrySeparate(ExpressionNode f, string x, string y, out ExpressionNode g, out ExpressionNode h)
    {
        g = Ex.Int(1); h = Ex.Int(1);
        var gPart = new List<ExpressionNode>(); var hPart = new List<ExpressionNode>();
        if (!Sort(f, false, x, y, gPart, hPart)) return false;
        g = gPart.Aggregate(Ex.Int(1), static (acc, n) => Ex.Mul(acc, n));
        h = hPart.Aggregate(Ex.Int(1), static (acc, n) => Ex.Mul(acc, n));
        g = Ex.SimplifyKeeping(g, []); h = Ex.SimplifyKeeping(h, []);
        return Ex.Mentions(h, y);
    }

    private static bool Sort(ExpressionNode node, bool invert, string x, string y, List<ExpressionNode> gPart, List<ExpressionNode> hPart)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Sort(product.Left, invert, x, y, gPart, hPart) && Sort(product.Right, invert, x, y, gPart, hPart);
            case BinaryExpression { Operator: "/" } quotient:
                return Sort(quotient.Left, invert, x, y, gPart, hPart) && Sort(quotient.Right, !invert, x, y, gPart, hPart);
            case BinaryExpression { Operator: "-" } negation when Ex.IsZero(negation.Left):
                gPart.Add(Ex.Int(-1));
                return Sort(negation.Right, invert, x, y, gPart, hPart);
            case UnaryExpression { Operator: "-" } negative:
                gPart.Add(Ex.Int(-1));
                return Sort(negative.Operand, invert, x, y, gPart, hPart);
        }
        var factor = invert ? Ex.Div(Ex.Int(1), node) : node;
        var mentionsX = Ex.Mentions(node, x);
        var mentionsY = Ex.Mentions(node, y);
        if (mentionsX && mentionsY) return false;
        (mentionsY ? hPart : gPart).Add(factor);
        return true;
    }

    /// <summary>An equation of order three or more is read when it is linear with constant rational coefficients: a_n y^(n) + ... + a_0 y = f(x).</summary>
    private static string? HigherOrder(ExpressionNode residual, string x, string y, int order, List<(int Order, ExpressionNode Point, ExpressionNode Value)> conditions, out string? diagnostic)
    {
        diagnostic = null;
        var names = Enumerable.Range(0, order + 1).Select(k => k == 0 ? y : y + DerivativeSuffix + k).ToArray();
        var coefficients = new ExpressionNode[order + 1];
        for (var k = order; k >= 0; k--)
        {
            var d = DifferentialEquations.OdeOperations.Diff(residual, names[k]);
            d = d is null ? null : DifferentialEquations.OdeOperations.Simplify(d);
            if (d is null || names.Any(n => Ex.Mentions(d, n)) || Ex.Mentions(d, x) || !Ex.TryRational(d, out _))
            { diagnostic = $"Equations of order {order} are read when they are a linear combination of {y} and its derivatives with constant rational coefficients, equal to a function of {x}."; return null; }
            coefficients[order - k] = d;
        }
        if (Ex.IsZero(coefficients[0])) { diagnostic = $"The {y}{new string((char)39, order)} term is missing, so this is not an equation of order {order}."; return null; }
        var forcing = residual;
        foreach (var name in names) forcing = Zero(forcing, name);
        forcing = Ex.SimplifyKeeping(Ex.Neg(forcing), []);
        var tail = "";
        if (conditions.Count > 0)
        {
            var values = new ExpressionNode?[order];
            ExpressionNode? point = null;
            foreach (var condition in conditions)
            {
                if (condition.Order >= order || values[condition.Order] is not null || (point is not null && point.CanonicalForm != condition.Point.CanonicalForm)) { values[0] = null; break; }
                point ??= condition.Point;
                values[condition.Order] = condition.Value;
            }
            if (conditions.Count != order || point is null || values.Any(static v => v is null))
            { diagnostic = $"An equation of order {order} takes {order} initial conditions at the same point, for example {y}(0)=1, {y}'(0)=0 and so on up to the derivative of order {order - 1}."; return null; }
            tail = $",{Source(point)},vector({string.Join(",", values.Select(v => Source(v!)))})";
        }
        return $"odeconstn(vector({string.Join(",", coefficients.Select(Source))}),{Source(forcing)},{x}{tail})";
    }

    private static string? SecondOrder(ExpressionNode residual, string x, string y, ExpressionNode xs, List<(int Order, ExpressionNode Point, ExpressionNode Value)> conditions, out string? diagnostic)
    {
        diagnostic = null;
        var (y2, y1) = (y + DerivativeSuffix + "2", y + DerivativeSuffix + "1");
        ExpressionNode? Coefficient(string name)
        {
            var d = DifferentialEquations.OdeOperations.Diff(residual, name);
            if (d is null) return null;
            d = DifferentialEquations.OdeOperations.Simplify(d);
            return Ex.Mentions(d, y2) || Ex.Mentions(d, y1) || Ex.Mentions(d, y) || Ex.Mentions(d, x) ? null : d;
        }
        var (a, b, c) = (Coefficient(y2), Coefficient(y1), Coefficient(y));
        if (a is null || b is null || c is null || !Ex.TryRational(a, out _) || !Ex.TryRational(b, out _) || !Ex.TryRational(c, out _))
        { diagnostic = $"Second order equations are read when they are a {y}'' + b {y}' + c {y} = f(x) with constant rational a, b and c."; return null; }
        if (Ex.IsZero(a)) { diagnostic = $"The {y}'' term is missing, so this is not a second order equation."; return null; }
        var forcing = Ex.SimplifyKeeping(Ex.Neg(Zero(Zero(Zero(residual, y2), y1), y)), []);
        var tail = "";
        if (conditions.Count > 0)
        {
            var value = conditions.FirstOrDefault(static c => c.Order == 0);
            var slope = conditions.FirstOrDefault(static c => c.Order == 1);
            if (conditions.Count != 2 || value.Value is null || slope.Value is null || value.Point.CanonicalForm != slope.Point.CanonicalForm)
            { diagnostic = $"A second order equation takes two initial conditions at the same point, for example {y}(0)=1, {y}'(0)=0."; return null; }
            tail = $",{Source(value.Point)},{Source(value.Value)},{Source(slope.Value)}";
        }
        var coefficients = $"{Source(a)},{Source(b)},{Source(c)}";
        return Ex.IsZero(forcing) ? $"odeconst({coefficients},{x}{tail})" : $"odeundet({coefficients},{Source(forcing)},{x}{tail})";
    }
}
