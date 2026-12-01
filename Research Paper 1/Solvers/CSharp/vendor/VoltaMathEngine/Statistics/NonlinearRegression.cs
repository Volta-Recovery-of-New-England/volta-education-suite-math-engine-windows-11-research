using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed record NonlinearFitOptions(int MaximumIterations = 200, double Tolerance = 1e-8, IReadOnlyDictionary<string, (double Minimum, double Maximum)>? Bounds = null)
{
    public NonlinearFitOptions Validate() => MaximumIterations is < 1 or > 100_000 || !double.IsFinite(Tolerance) || Tolerance <= 0 ? throw new ArgumentOutOfRangeException(nameof(MaximumIterations)) : this;
}

public sealed partial class RegressionService
{
    public RegressionModelContract FitExponential(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, bool BaseForm = false)
    {
        var pairs = NumericPairs(dataset, xColumnId, yColumnId, requirePositiveY: true);
        if (pairs.Valid.Count < 2) return InvalidModel(dataset, [xColumnId], yColumnId, "exponential", "regression.domain", "Exponential regression requires at least two positive response values.", pairs.Excluded);
        var linear = FitTransformed(dataset, pairs, xColumnId, yColumnId, responseTransform: value => Math.Log(value), inverse: value => Math.Exp(value), method: BaseForm ? "exponential-base" : "exponential-natural");
        var slope = linear.Parameters["b0"].ToDouble(); var intercept = linear.Parameters["intercept"].ToDouble(); var baseValue = BaseForm ? Math.Exp(slope) : Math.E; var parameters = new Dictionary<string, NumericValue> { ["a"] = NumericValue.Approximate(Math.Exp(intercept)), [BaseForm ? "b" : "k"] = NumericValue.Approximate(BaseForm ? baseValue : slope) };
        return linear with { Expression = BaseForm ? "exponential:a*b^x" : "exponential:a*e^(k*x)", Parameters = parameters, FitMethod = "log-linear" };
    }

    public RegressionModelContract FitLogarithmic(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId)
    {
        var pairs = NumericPairs(dataset, xColumnId, yColumnId, requirePositiveX: true);
        return pairs.Valid.Count < 2 ? InvalidModel(dataset, [xColumnId], yColumnId, "logarithmic", "regression.domain", "Logarithmic regression requires positive predictor values.", pairs.Excluded) : FitTransformed(dataset, pairs, xColumnId, yColumnId, responseTransform: value => value, predictorTransform: Math.Log, inverse: value => value, method: "logarithmic:y=a+b*ln(x)") with { Expression = "logarithmic:y=a+b*ln(x)" };
    }

    public RegressionModelContract FitPower(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId)
    {
        var pairs = NumericPairs(dataset, xColumnId, yColumnId, requirePositiveX: true, requirePositiveY: true);
        if (pairs.Valid.Count < 2) return InvalidModel(dataset, [xColumnId], yColumnId, "power", "regression.domain", "Power regression requires positive predictor and response values.", pairs.Excluded);
        var linear = FitTransformed(dataset, pairs, xColumnId, yColumnId, responseTransform: Math.Log, predictorTransform: Math.Log, inverse: Math.Exp, method: "power-log-linear"); var a = Math.Exp(linear.Parameters["intercept"].ToDouble()); var b = linear.Parameters["b0"].ToDouble();
        return linear with { Expression = "power:y=a*x^b", Parameters = new Dictionary<string, NumericValue> { ["a"] = NumericValue.Approximate(a), ["b"] = NumericValue.Approximate(b) } };
    }

    public RegressionModelContract FitNonlinear(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, IReadOnlyList<string> parameterNames, IReadOnlyList<double> initialParameters, Func<double, IReadOnlyDictionary<string, double>, double> model, NonlinearFitOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(model); options = (options ?? new()).Validate(); if (parameterNames.Count == 0 || parameterNames.Count != initialParameters.Count || parameterNames.Distinct(StringComparer.Ordinal).Count() != parameterNames.Count || initialParameters.Any(value => !double.IsFinite(value))) throw new ArgumentException("Nonlinear parameter definitions are invalid.");
        if (options.Bounds is not null && options.Bounds.Any(bound => !parameterNames.Contains(bound.Key, StringComparer.Ordinal) || !double.IsFinite(bound.Value.Minimum) || !double.IsFinite(bound.Value.Maximum) || bound.Value.Minimum > bound.Value.Maximum)) throw new ArgumentException("Nonlinear parameter bounds are invalid.");
        var pairs = NumericPairs(dataset, xColumnId, yColumnId); var parameters = initialParameters.ToArray(); var diagnostics = new List<StatisticalDiagnostic>();
        if (pairs.Valid.Count == 0) return InvalidModel(dataset, [xColumnId], yColumnId, "nonlinear", "regression.insufficient-sample", "No valid pairs are available for nonlinear fitting.", pairs.Excluded);
        var converged = false;
        const double machineEpsilon = 2.2204460492503131e-16;
        var parameterTolerance = Math.Sqrt(machineEpsilon);

        Dictionary<string, double> ValuesFor(double[] values) => values.Select((value, index) => (parameterNames[index], value)).ToDictionary(item => item.Item1, item => item.value, StringComparer.Ordinal);

        double Objective(double[] values, out double[] fitted)
        {
            var modelValues = ValuesFor(values);
            fitted = new double[pairs.Valid.Count];
            var error = 0d;
            for (var index = 0; index < pairs.Valid.Count; index++)
            {
                fitted[index] = model(pairs.Valid[index].X, modelValues);
                if (!double.IsFinite(fitted[index])) return double.PositiveInfinity;
                var residual = pairs.Valid[index].Y - fitted[index];
                error += residual * residual;
                if (!double.IsFinite(error)) return double.PositiveInfinity;
            }
            return error;
        }

        for (var iteration = 0; iteration < options.MaximumIterations; iteration++)
        {
            var error = Objective(parameters, out var fitted);
            if (!double.IsFinite(error))
            {
                diagnostics.Add(new("regression.invalid-objective", "The nonlinear objective became non-finite."));
                break;
            }
            var residuals = pairs.Valid.Select((pair, index) => pair.Y - fitted[index]).ToArray();
            var gradient = new double[parameters.Length];
            for (var parameter = 0; parameter < parameters.Length; parameter++)
            {
                var step = parameterTolerance * Math.Max(1, Math.Abs(parameters[parameter]));
                var lower = parameters[parameter] - step;
                var upper = parameters[parameter] + step;
                if (options.Bounds is not null && options.Bounds.TryGetValue(parameterNames[parameter], out var bound))
                {
                    lower = Math.Max(lower, bound.Minimum);
                    upper = Math.Min(upper, bound.Maximum);
                }
                var difference = upper - lower;
                if (difference <= 0 || !double.IsFinite(difference)) continue;
                var lowerParameters = parameters.ToArray();
                var upperParameters = parameters.ToArray();
                lowerParameters[parameter] = lower;
                upperParameters[parameter] = upper;
                var lowerValues = ValuesFor(lowerParameters);
                var upperValues = ValuesFor(upperParameters);
                for (var index = 0; index < pairs.Valid.Count; index++)
                {
                    var lowerPrediction = model(pairs.Valid[index].X, lowerValues);
                    var upperPrediction = model(pairs.Valid[index].X, upperValues);
                    if (!double.IsFinite(lowerPrediction) || !double.IsFinite(upperPrediction))
                    {
                        diagnostics.Add(new("regression.invalid-model-output", "The nonlinear model produced a non-finite value."));
                        break;
                    }
                    gradient[parameter] += residuals[index] * (upperPrediction - lowerPrediction) / difference;
                }
                if (diagnostics.Any(diagnostic => diagnostic.Code == "regression.invalid-model-output")) break;
            }
            if (diagnostics.Any(diagnostic => diagnostic.Code == "regression.invalid-model-output")) break;

            var gradientNorm = Math.Sqrt(gradient.Sum(value => value * value));
            if (!double.IsFinite(gradientNorm))
            {
                diagnostics.Add(new("regression.invalid-gradient", "The nonlinear gradient became non-finite."));
                break;
            }
            if (gradientNorm <= options.Tolerance * Math.Max(1, Math.Sqrt(error)))
            {
                converged = true;
                break;
            }

            var accepted = false;
            var stepSize = 0.1;
            for (var attempt = 0; attempt < 40; attempt++, stepSize *= 0.5)
            {
                var candidate = parameters.ToArray();
                for (var parameter = 0; parameter < candidate.Length; parameter++)
                {
                    candidate[parameter] += gradient[parameter] / gradientNorm * stepSize;
                    if (options.Bounds is not null && options.Bounds.TryGetValue(parameterNames[parameter], out var bound)) candidate[parameter] = Math.Clamp(candidate[parameter], bound.Minimum, bound.Maximum);
                }
                if (candidate.SequenceEqual(parameters)) break;
                var candidateError = Objective(candidate, out _);
                if (candidateError < error)
                {
                    parameters = candidate;
                    accepted = true;
                    break;
                }
            }
            if (!accepted)
            {
                diagnostics.Add(new("regression.optimizer-stalled", "Nonlinear fitting could not find a representable step that improves the objective."));
                break;
            }
        }
        if (!converged) diagnostics.Add(new("regression.non-converged", "Nonlinear fitting reached its termination limit without convergence."));
        var finalValues = ValuesFor(parameters); var finalObjective = Objective(parameters, out var finalFitted); var outputParameters = parameters.Select((value, index) => (parameterNames[index], NumericValue.Approximate(value))).ToDictionary(item => item.Item1, item => item.Item2, StringComparer.Ordinal);
        if (!double.IsFinite(finalObjective)) diagnostics.Add(new("regression.invalid-objective", "The nonlinear objective became non-finite."));
        return new($"model-{Guid.NewGuid():N}", dataset.Id, dataset.Version, [xColumnId], yColumnId, "nonlinear", outputParameters, finalFitted, pairs.Valid.Select((pair, index) => pair.Y - finalFitted[index]).ToArray(), pairs.Excluded, "normalized-gradient-descent", diagnostics, predictors => model(predictors[xColumnId], finalValues));
    }

    private static (IReadOnlyList<(double X, double Y)> Valid, IReadOnlySet<DatasetRowIdentity> Excluded, Exactness Exactness) NumericPairs(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, bool requirePositiveX = false, bool requirePositiveY = false)
    {
        var valid = new List<(double X, double Y)>(); var excluded = new HashSet<DatasetRowIdentity>(); var exact = true;
        foreach (var row in dataset.Rows) { var x = row.Get(xColumnId); var y = row.Get(yColumnId); if (x.Kind != DatasetValueKind.Numeric || y.Kind != DatasetValueKind.Numeric || !double.IsFinite(x.Number!.ToDouble()) || !double.IsFinite(y.Number!.ToDouble()) || requirePositiveX && x.Number.ToDouble() <= 0 || requirePositiveY && y.Number.ToDouble() <= 0) { excluded.Add(row.Id); continue; } exact &= x.Number!.Exactness == Exactness.Exact && y.Number!.Exactness == Exactness.Exact; valid.Add((x.Number.ToDouble(), y.Number.ToDouble())); }
        return (valid, excluded, exact ? Exactness.Exact : Exactness.Approximate);
    }

    private RegressionModelContract FitTransformed(StatisticalDataset dataset, (IReadOnlyList<(double X, double Y)> Valid, IReadOnlySet<DatasetRowIdentity> Excluded, Exactness Exactness) pairs, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, Func<double, double> responseTransform, Func<double, double>? predictorTransform = null, Func<double, double>? inverse = null, string method = "transformed")
    {
        predictorTransform ??= value => value; inverse ??= value => value; var x = pairs.Valid.Select(pair => predictorTransform(pair.X)).ToArray(); var y = pairs.Valid.Select(pair => responseTransform(pair.Y)).ToArray(); var result = FitLeastSquares(x, y); var fitted = pairs.Valid.Select(pair => inverse(result.Intercept + result.Slope * predictorTransform(pair.X))).ToArray(); return new($"model-{Guid.NewGuid():N}", dataset.Id, dataset.Version, [xColumnId], yColumnId, method, new Dictionary<string, NumericValue> { ["intercept"] = NumericValue.Approximate(result.Intercept), ["b0"] = NumericValue.Approximate(result.Slope) }, fitted, pairs.Valid.Select((pair, index) => pair.Y - fitted[index]).ToArray(), pairs.Excluded, method, result.Diagnostics);
    }
    private static (double Intercept, double Slope, IReadOnlyList<StatisticalDiagnostic> Diagnostics) FitLeastSquares(IReadOnlyList<double> x, IReadOnlyList<double> y) { var meanX = x.Average(); var meanY = y.Average(); var denominator = x.Sum(value => Math.Pow(value - meanX, 2)); if (denominator == 0) return (double.NaN, double.NaN, [new("regression.constant-predictor", "The transformed predictor is constant.", Application.ErrorSeverity.Error)]); var slope = x.Zip(y, (xValue, yValue) => (xValue - meanX) * (yValue - meanY)).Sum() / denominator; return (meanY - slope * meanX, slope, []); }
    private static RegressionModelContract InvalidModel(StatisticalDataset dataset, IReadOnlyList<DatasetColumnIdentity> predictors, DatasetColumnIdentity response, string expression, string code, string message, IReadOnlySet<DatasetRowIdentity> excluded) => new($"model-{Guid.NewGuid():N}", dataset.Id, dataset.Version, predictors, response, expression, new Dictionary<string, NumericValue>(), [], [], excluded, "validation", [new(code, message, Application.ErrorSeverity.Error)]);
}
