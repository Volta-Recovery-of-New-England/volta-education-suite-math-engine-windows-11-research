using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Formulas;

public sealed record Mu2FormulaLibrary(IReadOnlyList<FormulaLibraryEntry> Entries, FormulaCoverageManifest CoverageManifest,
    IReadOnlyList<FormulaSolveTargetExample>? SolveExamples = null)
{
    public Mu2FormulaLibrary Validate()
    {
        if (Entries is null || CoverageManifest is null) throw new ArgumentException("The MU2 formula library requires entries and a coverage manifest.");
        CoverageManifest.Validate(Entries);
        var result = new FormulaContentValidationHarness().Validate(Entries, SolveExamples);
        if (!result.IsValid) throw new ArgumentException("MU2 formula library content validation failed: " + string.Join("; ", result.Issues.Where(issue => issue.Severity == FormulaContentIssueSeverity.Error).Select(issue => issue.Detail)));
        return this;
    }
}

/// <summary>Registered formula knowledge for the mathematical providers available in MU2 A through G.</summary>
public static class Mu2FormulaLibraryCatalog
{
    public static Mu2FormulaLibrary Create()
    {
        var parser = new MathExpressionParser();
        var entries = new List<FormulaLibraryEntry>();
        void Add(string id, string title, string source, string category, string guidance,
            FormulaCoverageStatus status, IReadOnlyList<FormulaVariableDefinition> variables,
            IReadOnlyList<FormulaApplicabilityCondition>? conditions = null, FormulaDimension? outputDimension = null,
            IReadOnlyList<string>? aliases = null, FormulaMathematicalType mathematicalType = FormulaMathematicalType.Equation)
        {
            var parsed = parser.Parse(source);
            if (!parsed.IsSuccess || parsed.Expression is null) throw new InvalidOperationException($"Catalog formula '{id}' does not parse: {parsed.Diagnostic}");
            var entry = new FormulaLibraryEntry(id, 1, title, parsed.Expression, mathematicalType,
                [category], aliases ?? [], variables, conditions ?? [], outputDimension, [], [], guidance).Validate();
            entries.Add(entry);
        }

        var length = new FormulaDimension(new Dictionary<string, int> { ["length"] = 1 });
        var area = new FormulaDimension(new Dictionary<string, int> { ["length"] = 2 });
        var volume = new FormulaDimension(new Dictionary<string, int> { ["length"] = 3 });
        FormulaVariableDefinition V(string name, string meaning, FormulaDimension? dimension = null, FormulaConditionKind? constraint = null)
            => new(name, meaning, FormulaMathematicalType.Scalar, dimension, constraint);
        FormulaApplicabilityCondition C(string id, string predicate, FormulaConditionKind kind, string explanation, string symbol)
            => new(id, predicate, kind, explanation, new SymbolExpression(symbol));
        void Geometry(string id, string title, string source, string category, string guidance, FormulaDimension? result, params FormulaVariableDefinition[] variables)
            => Add(id, title, source, category, guidance, FormulaCoverageStatus.Executable, variables, outputDimension: result);
        void Algebra(string id, string title, string source, string category, string guidance, params FormulaVariableDefinition[] variables)
            => Add(id, title, source, category, guidance, FormulaCoverageStatus.Executable, variables);
        void Statistics(string id, string title, string source, string guidance, params FormulaVariableDefinition[] variables)
            => Add(id, title, source, "statistics.descriptive", guidance, FormulaCoverageStatus.Executable, variables);
        void Finance(string id, string title, string source, string guidance, params FormulaVariableDefinition[] variables)
            => Add(id, title, source, "finance.time-value", guidance, FormulaCoverageStatus.Executable, variables);

        Algebra("algebra.slope", "Slope", "m=(y_2-y_1)/(x_2-x_1)", "algebra.linear", "Use this relation to compare vertical and horizontal change between two points.",
            V("m", "slope"), V("y_1", "first point vertical coordinate"), V("y_2", "second point vertical coordinate"), V("x_1", "first point horizontal coordinate"), V("x_2", "second point horizontal coordinate"));
        Algebra("algebra.point-slope", "Point-slope relation", "y-y_1=m*(x-x_1)", "algebra.linear", "Use this relation when the slope and one point on a line are known.",
            V("y", "vertical coordinate"), V("y_1", "known vertical coordinate"), V("m", "slope"), V("x", "horizontal coordinate"), V("x_1", "known horizontal coordinate"));
        Algebra("algebra.slope-intercept", "Slope-intercept relation", "y=m*x+b", "algebra.linear", "Use this relation to represent a line by its slope and vertical intercept.",
            V("y", "vertical coordinate"), V("m", "slope"), V("x", "horizontal coordinate"), V("b", "vertical intercept"));
        Algebra("algebra.quadratic.standard", "Quadratic equation", "a*x^2+b*x+c=0", "algebra.quadratic", "Use this standard form to identify the coefficients of a quadratic equation.",
            V("a", "quadratic coefficient"), V("b", "linear coefficient"), V("c", "constant term"), V("x", "unknown value"));
        Algebra("algebra.quadratic.discriminant", "Quadratic discriminant", "D=b^2-4*a*c", "algebra.quadratic", "Use the discriminant to classify the real roots of a quadratic equation.",
            V("D", "discriminant"), V("a", "quadratic coefficient"), V("b", "linear coefficient"), V("c", "constant term"));
        Algebra("algebra.quadratic.root-plus", "Quadratic root with positive radical", "x=(-b+sqrt(D))/(2*a)", "algebra.quadratic", "Use this branch of the quadratic formula when the positive radical is selected.",
            V("x", "root"), V("a", "quadratic coefficient"), V("b", "linear coefficient"), V("D", "discriminant", constraint: FormulaConditionKind.Nonnegative));
        Algebra("algebra.quadratic.root-minus", "Quadratic root with negative radical", "x=(-b-sqrt(D))/(2*a)", "algebra.quadratic", "Use this branch of the quadratic formula when the negative radical is selected.",
            V("x", "root"), V("a", "quadratic coefficient"), V("b", "linear coefficient"), V("D", "discriminant", constraint: FormulaConditionKind.Nonnegative));
        Algebra("algebra.difference-of-squares", "Difference of squares", "a^2-b^2=(a-b)*(a+b)", "algebra.identities", "Use this identity to factor a difference of two squares.",
            V("a", "first value"), V("b", "second value"));
        Algebra("algebra.exponent-product", "Product of powers with the same base", "a^m*a^n=a^(m+n)", "algebra.exponents", "Use this identity to combine powers that have the same base.",
            V("a", "shared base"), V("m", "first exponent"), V("n", "second exponent"));
        Algebra("algebra.exponent-quotient", "Quotient of powers with the same base", "a^m/a^n=a^(m-n)", "algebra.exponents", "Use this identity to subtract exponents when dividing powers with the same nonzero base.",
            V("a", "shared base", constraint: FormulaConditionKind.Nonzero), V("m", "numerator exponent"), V("n", "denominator exponent"));

        Add("geometry.circle.area", "Circle area", "A=pi*r^2", "geometry.planar", "Use the radius to compute the area enclosed by a circle.", FormulaCoverageStatus.Executable,
            [V("A", "circle area", area), V("r", "circle radius", length, FormulaConditionKind.Nonnegative)], [C("radius-domain", "r>=0", FormulaConditionKind.Nonnegative, "The radius is nonnegative.", "r")], area,
            aliases: ["area of a circle", "area of circle", "πr²"]);
        Geometry("geometry.circle.circumference", "Circle circumference", "C=2*pi*r", "geometry.planar", "Use the radius to compute the distance around a circle.", length,
            V("C", "circle circumference", length), V("r", "circle radius", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.rectangle.area", "Rectangle area", "A=l*w", "geometry.planar", "Use the side lengths to compute the area of a rectangle.", area,
            V("A", "rectangle area", area), V("l", "rectangle length", length, FormulaConditionKind.Nonnegative), V("w", "rectangle width", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.rectangle.perimeter", "Rectangle perimeter", "P=2*l+2*w", "geometry.planar", "Use both side lengths to compute the perimeter of a rectangle.", length,
            V("P", "rectangle perimeter", length), V("l", "rectangle length", length, FormulaConditionKind.Nonnegative), V("w", "rectangle width", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.triangle.area", "Triangle area", "A=b*h/2", "geometry.planar", "Use the base and perpendicular height to compute triangle area.", area,
            V("A", "triangle area", area), V("b", "base length", length, FormulaConditionKind.Nonnegative), V("h", "perpendicular height", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.pythagorean-theorem", "Pythagorean theorem", "c^2=a^2+b^2", "geometry.planar", "Use this relation for the side lengths of a right triangle.", area,
            V("a", "first leg", length, FormulaConditionKind.Nonnegative), V("b", "second leg", length, FormulaConditionKind.Nonnegative), V("c", "hypotenuse", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.sphere.volume", "Sphere volume", "V=4*pi*r^3/3", "geometry.solid", "Use the radius to compute the volume of a sphere.", volume,
            V("V", "sphere volume", volume), V("r", "sphere radius", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.cylinder.volume", "Cylinder volume", "V=pi*r^2*h", "geometry.solid", "Use the base radius and height to compute the volume of a cylinder.", volume,
            V("V", "cylinder volume", volume), V("r", "base radius", length, FormulaConditionKind.Nonnegative), V("h", "cylinder height", length, FormulaConditionKind.Nonnegative));
        Geometry("geometry.cone.volume", "Cone volume", "V=pi*r^2*h/3", "geometry.solid", "Use the base radius and height to compute the volume of a cone.", volume,
            V("V", "cone volume", volume), V("r", "base radius", length, FormulaConditionKind.Nonnegative), V("h", "cone height", length, FormulaConditionKind.Nonnegative));

        Statistics("statistics.mean-three-values", "Mean of three values", "mean=(x_1+x_2+x_3)/3", "Use this arithmetic relation for the mean of exactly three observations.",
            V("mean", "arithmetic mean"), V("x_1", "first observation"), V("x_2", "second observation"), V("x_3", "third observation"));
        Statistics("statistics.range-three-values", "Range of three values", "range=max(x_1,x_2,x_3)-min(x_1,x_2,x_3)", "Use the largest and smallest of three observations to compute their range.",
            V("range", "range"), V("x_1", "first observation"), V("x_2", "second observation"), V("x_3", "third observation"));
        Statistics("statistics.population-variance-three-values", "Population variance of three values", "sigma^2=((x_1-mu)^2+(x_2-mu)^2+(x_3-mu)^2)/3", "Use this relation for population variance when the population has three observations.",
            V("sigma", "population standard deviation"), V("mu", "population mean"), V("x_1", "first observation"), V("x_2", "second observation"), V("x_3", "third observation"));
        Statistics("statistics.sample-variance-three-values", "Sample variance of three values", "s^2=((x_1-xbar)^2+(x_2-xbar)^2+(x_3-xbar)^2)/2", "Use this relation for sample variance from three observations and their sample mean.",
            V("s", "sample standard deviation"), V("xbar", "sample mean"), V("x_1", "first observation"), V("x_2", "second observation"), V("x_3", "third observation"));
        Statistics("statistics.z-score", "Z-score", "z=(x-mu)/sigma", "Use this relation to express a value's distance from the mean in standard deviations.",
            V("z", "standard score"), V("x", "observation"), V("mu", "population mean"), V("sigma", "population standard deviation", constraint: FormulaConditionKind.Positive));
        Statistics("statistics.standard-deviation", "Standard deviation", "sigma=sqrt(variance)", "Use this relation to express variance on the original measurement scale.",
            V("sigma", "standard deviation"), V("variance", "variance", constraint: FormulaConditionKind.Nonnegative));
        Statistics("statistics.standard-error", "Standard error of the mean", "SE=sigma/sqrt(n)", "Use this relation for the standard error when observations are independent and share a common standard deviation.",
            V("SE", "standard error"), V("sigma", "standard deviation", constraint: FormulaConditionKind.Nonnegative), V("n", "sample size", constraint: FormulaConditionKind.Positive));
        Statistics("statistics.interquartile-range", "Interquartile range", "IQR=Q_3-Q_1", "Use the first and third quartiles to compute the spread of the middle half of a distribution.",
            V("IQR", "interquartile range"), V("Q_1", "first quartile"), V("Q_3", "third quartile"));

        // The stable ID follows the finance workflow's definition (amount after simple interest), so the library,
        // the template palette and the executable provider all mean the same relation under one ID.
        Finance("finance.simple-interest", "Simple interest", "A=P*(1+r*t)", "Use this relation when interest accrues linearly without compounding.",
            V("A", "amount after interest"), V("P", "principal"), V("r", "interest rate"), V("t", "time"));
        Finance("finance.simple-future-value", "Simple-interest future value", "FV=P*(1+r*t)", "Use this relation to compute future value under simple interest.",
            V("FV", "future value"), V("P", "principal"), V("r", "interest rate"), V("t", "time"));
        Finance("finance.compound-future-value", "Compound-interest future value", "FV=P*(1+r/n)^(n*t)", "Use this relation for periodic compounding with a stated annual rate and frequency.",
            V("FV", "future value"), V("P", "principal"), V("r", "annual interest rate"), V("n", "compounding periods per year", constraint: FormulaConditionKind.Positive), V("t", "time in years"));
        Finance("finance.continuous-future-value", "Continuously compounded future value", "FV=P*e^(r*t)", "Use this relation when growth is modeled with continuous compounding.",
            V("FV", "future value"), V("P", "principal"), V("r", "annual interest rate"), V("t", "time in years"));
        Finance("finance.present-value", "Present value", "PV=FV/(1+r)^t", "Use this relation to discount a future amount by a periodic rate.",
            V("PV", "present value"), V("FV", "future value"), V("r", "periodic discount rate"), V("t", "number of periods"));
        Finance("finance.loan-payment", "Fixed loan payment", "PMT=PV*r*(1+r)^n/((1+r)^n-1)", "Use this relation for equal payments on a fixed-rate loan with periodic compounding.",
            V("PMT", "payment per period"), V("PV", "present loan balance"), V("r", "periodic interest rate"), V("n", "number of payments", constraint: FormulaConditionKind.Positive));
        Finance("finance.return-on-investment", "Return on investment", "ROI=(final-initial)/initial*100", "Use this relation to express the change in value relative to the initial investment as a percentage.",
            V("ROI", "return on investment percentage"), V("final", "final value"), V("initial", "initial value", constraint: FormulaConditionKind.Nonzero));

        Add("calculus.derivative.first", "First derivative", "diff(f,x)", category: "calculus.differential", guidance: "Use this notation for the derivative of a function with respect to a variable.",
            status: FormulaCoverageStatus.ProviderGated, variables: new[] { V("f", "function") with { MathematicalType = FormulaMathematicalType.Function }, V("x", "differentiation variable") },
            aliases: ["derivative", "differentiate"], mathematicalType: FormulaMathematicalType.Function);
        Add("calculus.integral.definite", "Definite integral", "integral(f,x,a,b)", category: "calculus.differential", guidance: "Use this notation for the accumulated value of a function over stated bounds.",
            status: FormulaCoverageStatus.ProviderGated, variables: new[] { V("f", "integrand") with { MathematicalType = FormulaMathematicalType.Function }, V("x", "integration variable"), V("a", "lower bound"), V("b", "upper bound") },
            aliases: ["integral", "area under curve"], mathematicalType: FormulaMathematicalType.Function);
        Add("probability.event", "Event probability", "P(A)", category: "probability.events", guidance: "Use this notation for the probability assigned to an event.", status: FormulaCoverageStatus.ProviderGated,
            variables: new[] { V("A", "event") }, aliases: ["probability", "chance"], mathematicalType: FormulaMathematicalType.Statistic);

        var algebraSlopeIndex = entries.FindIndex(entry => entry.Id == "algebra.slope");
        entries[algebraSlopeIndex] = entries[algebraSlopeIndex] with { RelatedFormulas = [new("algebra.point-slope", FormulaRelationshipKind.SpecialCase, false), new("algebra.slope-intercept", FormulaRelationshipKind.RelatedTopic, false)] };
        var circleAreaIndex = entries.FindIndex(entry => entry.Id == "geometry.circle.area");
        entries[circleAreaIndex] = entries[circleAreaIndex] with { RelatedFormulas = [new("geometry.circle.circumference", FormulaRelationshipKind.RelatedTopic, true)] };

        // Each declared target carries one worked assignment that satisfies the canonical equation. The content gate re-checks it,
        // so a target can only be declared for a formula the shared solver can invert.
        var solveExamples = new List<FormulaSolveTargetExample>();
        void Solvable(string id, string assignments, params string[] targets)
        {
            var index = entries.FindIndex(entry => entry.Id == id);
            var values = assignments.Split(';').Select(pair => pair.Split('=', 2)).ToDictionary(pair => pair[0], pair =>
            {
                var parsed = parser.Parse(pair[1]);
                if (!parsed.IsSuccess || parsed.Expression is null) throw new InvalidOperationException($"Solve example for '{id}' does not parse: {pair[1]}");
                return parsed.Expression;
            });
            entries[index] = entries[index] with { SupportedSolveTargets = targets };
            solveExamples.AddRange(targets.Select(target => new FormulaSolveTargetExample(id, target, $"{id}.solve-{target}", values)));
        }
        Solvable("algebra.slope-intercept", "y=7;m=2;x=3;b=1", "y", "m", "x", "b");
        Solvable("geometry.circle.area", "A=4*pi;r=2", "A", "r");
        Solvable("geometry.circle.circumference", "C=4*pi;r=2", "C", "r");
        Solvable("geometry.rectangle.area", "A=12;l=3;w=4", "A", "l", "w");
        Solvable("geometry.rectangle.perimeter", "P=14;l=3;w=4", "P", "l", "w");
        Solvable("geometry.triangle.area", "A=12;b=6;h=4", "A", "b", "h");
        Solvable("geometry.pythagorean-theorem", "a=3;b=4;c=5", "a", "b", "c");
        Solvable("statistics.z-score", "z=1;x=7;mu=5;sigma=2", "z", "x", "mu", "sigma");
        Solvable("finance.simple-interest", "A=110;P=100;r=1/20;t=2", "A", "P", "r", "t");
        Solvable("finance.return-on-investment", "ROI=20;final=60;initial=50", "ROI", "final");
        Solvable("finance.compound-future-value", "FV=1210;P=1000;r=1/10;n=1;t=2", "FV", "P", "r", "t");
        Solvable("finance.present-value", "PV=100;FV=121;r=1/10;t=2", "PV", "FV", "r", "t");

        var categories = entries.SelectMany(entry => entry.Categories).Distinct(StringComparer.Ordinal).OrderBy(id => id, StringComparer.Ordinal)
            .Select(id => new FormulaCoverageCategory(id, entries.Where(entry => entry.Categories.Contains(id, StringComparer.Ordinal)).Select(entry => entry.Id).ToArray())).ToArray();
        var coverage = new FormulaCoverageManifest(1, categories,
            entries.Select(entry => new FormulaCoverageEntry(entry.Id, StatusFor(entry.Id), entry.Categories, ProviderId: ProviderFor(entry.Id))).ToArray());
        return new Mu2FormulaLibrary(entries, coverage, solveExamples).Validate();
    }

    private static FormulaCoverageStatus StatusFor(string id) => id.StartsWith("calculus.", StringComparison.Ordinal) || id.StartsWith("probability.", StringComparison.Ordinal)
        ? FormulaCoverageStatus.ProviderGated : FormulaCoverageStatus.Executable;

    private static string ProviderFor(string id) => id.StartsWith("algebra.", StringComparison.Ordinal) ? "calculator-cas"
        : id.StartsWith("geometry.", StringComparison.Ordinal) ? "geometry-engine"
        : id.StartsWith("statistics.", StringComparison.Ordinal) ? "statistics-engine"
        : id.StartsWith("finance.", StringComparison.Ordinal) ? "finance-workflow"
        : id.StartsWith("calculus.", StringComparison.Ordinal) ? "differential-calculus"
        : id.StartsWith("probability.", StringComparison.Ordinal) ? "probability-engine"
        : throw new ArgumentOutOfRangeException(nameof(id));
}
