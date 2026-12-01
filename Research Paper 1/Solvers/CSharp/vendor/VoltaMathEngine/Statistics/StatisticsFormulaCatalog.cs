namespace VoltaMathEngine.Statistics;

/// <summary>One reference formula, written in the plain-text notation the formula views display.</summary>
public sealed record StatisticsFormulaDefinition(string FormulaId, string Name, string Topic, string Expression);

/// <summary>
/// The common formulas behind what the Statistics page computes and plots, so a reader can check a result
/// by hand. Each topic matches an action on the page, and the conventions match the ones the page uses:
/// quantiles by linear interpolation, box-plot fences at 1.5 times the interquartile range, and a
/// one-sample t interval.
/// </summary>
public static class StatisticsFormulaCatalog
{
    public static IReadOnlyList<StatisticsFormulaDefinition> Create() => All;

    private static readonly StatisticsFormulaDefinition[] All =
    [
        new("statistics.mean", "Mean", "Summary", "m=sum(x_i)/n"),
        new("statistics.median", "Median", "Summary", "M=x_((n+1)/2)"),
        new("statistics.range", "Range", "Summary", "R=x_max-x_min"),
        new("statistics.sample-variance", "Sample variance", "Summary", "s^2=sum((x_i-m)^2)/(n-1)"),
        new("statistics.population-variance", "Population variance", "Summary", "v^2=sum((x_i-m)^2)/n"),
        new("statistics.sample-standard-deviation", "Sample standard deviation", "Summary", "s=sqrt(sum((x_i-m)^2)/(n-1))"),
        new("statistics.standard-error", "Standard error of the mean", "Summary", "SE=s/sqrt(n)"),
        new("statistics.coefficient-of-variation", "Coefficient of variation", "Summary", "CV=s/m"),
        new("statistics.z-score", "Z-score", "Summary", "z=(x-m)/s"),
        new("statistics.quantile-position", "Quantile position", "Box plot", "h=(n-1)*p+1"),
        new("statistics.interquartile-range", "Interquartile range", "Box plot", "IQR=Q3-Q1"),
        new("statistics.lower-fence", "Lower outlier fence", "Box plot", "L=Q1-1.5*IQR"),
        new("statistics.upper-fence", "Upper outlier fence", "Box plot", "U=Q3+1.5*IQR"),
        new("statistics.histogram-bin-width", "Histogram bin width", "Histogram", "w=(x_max-x_min)/k"),
        new("statistics.relative-frequency", "Relative frequency", "Histogram", "f=c/n"),
        new("statistics.histogram-density", "Histogram density", "Histogram", "d=c/(n*w)"),
        new("statistics.qq-plotting-position", "Q-Q plotting position", "Q-Q plot", "p_i=(i-0.5)/n"),
        new("statistics.pearson-correlation", "Correlation coefficient", "Scatter", "r=sum((x_i-mx)*(y_i-my))/sqrt(sum((x_i-mx)^2)*sum((y_i-my)^2))"),
        new("statistics.regression-slope", "Regression slope", "Regression", "b=sum((x_i-mx)*(y_i-my))/sum((x_i-mx)^2)"),
        new("statistics.regression-intercept", "Regression intercept", "Regression", "a=my-b*mx"),
        new("statistics.regression-line", "Regression line", "Regression", "y=a+b*x"),
        new("statistics.residual", "Residual", "Regression", "e_i=y_i-(a+b*x_i)"),
        new("statistics.coefficient-of-determination", "Coefficient of determination", "Regression", "R^2=1-sum(e_i^2)/sum((y_i-my)^2)"),
        new("statistics.residual-standard-error", "Residual standard error", "Regression", "s_e=sqrt(sum(e_i^2)/(n-2))"),
        new("statistics.mean-confidence-interval", "Confidence interval for the mean", "Interval", "m-t*s/sqrt(n)<=μ<=m+t*s/sqrt(n)"),
        new("statistics.margin-of-error", "Margin of error", "Interval", "E=t*s/sqrt(n)"),
        new("statistics.degrees-of-freedom", "Degrees of freedom", "Interval", "df=n-1"),
    ];
}
