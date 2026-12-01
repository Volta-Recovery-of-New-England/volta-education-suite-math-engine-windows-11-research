using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations;

public enum OdeMethod { Euler, Heun, Rk4, AdaptiveRk45 }

/// <summary>Why an integration stopped. Only <see cref="ReachedEnd"/> and <see cref="Event"/> mean the run did what was asked.</summary>
public enum OdeTermination { ReachedEnd, Event, StepLimit, StepTooSmall, NonFinite, InvalidArgument }

/// <summary>A watched function g(t, y) crossing zero. Direction is +1 for rising, -1 for falling and 0 for either.</summary>
public sealed record OdeEventSpec(Func<double, double[], double> Function, int Direction = 0, bool Terminal = false);

public sealed record OdeEvent(int Index, double Time, double[] State, bool Terminal);

public sealed record OdeOptions(
    NumericalTolerance Tolerance,
    double Step = 0,
    double MinimumStep = 1e-14,
    int MaximumSteps = 100_000,
    ImmutableArray<OdeEventSpec> Events = default)
{
    public static OdeOptions Default { get; } = new(NumericalTolerance.Tight);
}

/// <summary>
/// A numerical solution of y' = f(t, y): the accepted points, the derivative at each, and the bookkeeping that says how far to trust it.
/// Evaluation between points is cubic Hermite dense output and is a numerical interpolant, not a symbolic solution.
/// A run that stopped for any reason other than reaching the end is marked incomplete and its points are only the part that was covered.
/// </summary>
public sealed record OdeSolution(
    string Method,
    ImmutableArray<double> Times,
    ImmutableArray<double[]> States,
    ImmutableArray<double[]> Derivatives,
    int Accepted,
    int Rejected,
    int Evaluations,
    OdeTermination Termination,
    NumericalTolerance Tolerance,
    double LargestLocalErrorEstimate,
    ImmutableArray<OdeEvent> Events,
    string? Diagnostic)
{
    public bool Complete => Termination is OdeTermination.ReachedEnd or OdeTermination.Event;
    public double[] Final => States[^1];
    public double FinalTime => Times[^1];

    /// <summary>The state at <paramref name="t"/> by Hermite interpolation between the accepted points; refused outside the covered interval.</summary>
    public bool TryEvaluate(double t, out double[] state)
    {
        state = [];
        if (Times.Length == 0) return false;
        var forward = Times[^1] >= Times[0];
        var lo = forward ? Times[0] : Times[^1];
        var hi = forward ? Times[^1] : Times[0];
        if (!(t >= lo && t <= hi)) return false;
        var index = 0;
        for (var i = 0; i + 1 < Times.Length; i++)
        {
            var a = Times[i];
            var b = Times[i + 1];
            if ((t - a) * (t - b) <= 0) { index = i; break; }
            index = i;
        }
        if (Times.Length == 1) { state = (double[])States[0].Clone(); return true; }
        state = Hermite(Times[index], Times[index + 1], States[index], States[index + 1], Derivatives[index], Derivatives[index + 1], t);
        return true;
    }

    internal static double[] Hermite(double t0, double t1, double[] y0, double[] y1, double[] d0, double[] d1, double t)
    {
        var h = t1 - t0;
        var s = (t - t0) / h;
        var s2 = s * s;
        var s3 = s2 * s;
        var h00 = 2 * s3 - 3 * s2 + 1;
        var h10 = s3 - 2 * s2 + s;
        var h01 = -2 * s3 + 3 * s2;
        var h11 = s3 - s2;
        var result = new double[y0.Length];
        for (var i = 0; i < result.Length; i++) result[i] = h00 * y0[i] + h10 * h * d0[i] + h01 * y1[i] + h11 * h * d1[i];
        return result;
    }
}

/// <summary>Initial value problem integrators behind one interface. Euler is a baseline and is never described as accurate.</summary>
public static class OdeSolver
{
    public delegate double[] Rhs(double t, double[] y);

    public static OdeSolution Solve(Rhs f, double t0, double[] y0, double t1, OdeMethod method, OdeOptions? options = null)
    {
        var active = options ?? OdeOptions.Default;
        var name = method switch { OdeMethod.Euler => "euler", OdeMethod.Heun => "heun", OdeMethod.Rk4 => "rk4", _ => "dormand-prince 5(4)" };
        if (!double.IsFinite(t0) || !double.IsFinite(t1) || y0.Length == 0 || y0.Any(static v => !double.IsFinite(v)))
            return Refused(name, active, "The interval ends and the initial state must be finite, and the state must not be empty.");
        if (!active.Tolerance.IsValid) return Refused(name, active, "The tolerance must be finite, non-negative and not zero.");
        if (t0 == t1) return Single(name, f, t0, y0, active);
        var run = new Run(f, active, name, t0, y0, t1);
        return method == OdeMethod.AdaptiveRk45 ? run.Adaptive() : run.Fixed(method);
    }

    private static OdeSolution Refused(string name, OdeOptions options, string diagnostic)
        => new(name, [], [], [], 0, 0, 0, OdeTermination.InvalidArgument, options.Tolerance, double.NaN, [], diagnostic);

    private static OdeSolution Single(string name, Rhs f, double t, double[] y, OdeOptions options)
        => new(name, [t], [(double[])y.Clone()], [f(t, y)], 0, 0, 1, OdeTermination.ReachedEnd, options.Tolerance, 0, [], null);

    private sealed class Run
    {
        private readonly Rhs _f;
        private readonly OdeOptions _options;
        private readonly string _name;
        private readonly double _t0, _t1;
        private readonly List<double> _times = [];
        private readonly List<double[]> _states = [];
        private readonly List<double[]> _derivs = [];
        private readonly List<OdeEvent> _events = [];
        private int _accepted, _rejected, _evaluations;
        private double _worstError;
        private double[] _y;
        private double _t;

        public Run(Rhs f, OdeOptions options, string name, double t0, double[] y0, double t1)
        {
            _f = f; _options = options; _name = name; _t0 = t0; _t1 = t1; _t = t0; _y = (double[])y0.Clone();
        }

        private double[] Eval(double t, double[] y) { _evaluations++; return _f(t, y); }

        private void Record(double t, double[] y, double[] d) { _times.Add(t); _states.Add((double[])y.Clone()); _derivs.Add((double[])d.Clone()); }

        private OdeSolution Finish(OdeTermination termination, string? diagnostic)
            => new(_name, [.. _times], [.. _states], [.. _derivs], _accepted, _rejected, _evaluations, termination, _options.Tolerance, _worstError, [.. _events], diagnostic);

        private static bool AllFinite(double[] v) { foreach (var x in v) if (!double.IsFinite(x)) return false; return true; }

        public OdeSolution Fixed(OdeMethod method)
        {
            var span = _t1 - _t0;
            var steps = _options.Step > 0 ? (int)Math.Ceiling(Math.Abs(span) / _options.Step - 1e-12) : 1000;
            steps = Math.Max(steps, 1);
            if (steps > _options.MaximumSteps) return Refused(_name, _options, $"The requested step needs {steps} steps, over the limit of {_options.MaximumSteps}.");
            var h = span / steps;
            var d = Eval(_t, _y);
            if (!AllFinite(d)) return Finish(OdeTermination.NonFinite, "The right-hand side is not finite at the start.");
            Record(_t, _y, d);
            var previousEvents = EventValues(_t, _y);
            for (var step = 0; step < steps; step++)
            {
                var ynew = method switch { OdeMethod.Euler => EulerStep(_t, _y, d, h), OdeMethod.Heun => HeunStep(_t, _y, d, h), _ => Rk4Step(_t, _y, d, h) };
                var tnew = step == steps - 1 ? _t1 : _t0 + (step + 1) * h;
                if (!AllFinite(ynew)) return Finish(OdeTermination.NonFinite, "The state became non-finite; the points so far are incomplete output.");
                var dnew = Eval(tnew, ynew);
                if (!AllFinite(dnew)) return Finish(OdeTermination.NonFinite, "The right-hand side became non-finite; the points so far are incomplete output.");
                _accepted++;
                if (CheckEvents(_t, _y, d, tnew, ynew, dnew, ref previousEvents, out var stop))
                    return Finish(OdeTermination.Event, stop);
                _t = tnew; _y = ynew; d = dnew;
                Record(_t, _y, d);
            }
            return Finish(OdeTermination.ReachedEnd, method == OdeMethod.Euler ? "Euler is a first-order baseline; do not read its digits as accurate." : null);
        }

        private double[] EulerStep(double t, double[] y, double[] d, double h)
        {
            var r = new double[y.Length];
            for (var i = 0; i < r.Length; i++) r[i] = y[i] + h * d[i];
            return r;
        }

        private double[] HeunStep(double t, double[] y, double[] d, double h)
        {
            var predictor = EulerStep(t, y, d, h);
            var d2 = Eval(t + h, predictor);
            var r = new double[y.Length];
            for (var i = 0; i < r.Length; i++) r[i] = y[i] + h * 0.5 * (d[i] + d2[i]);
            return r;
        }

        private double[] Rk4Step(double t, double[] y, double[] k1, double h)
        {
            var n = y.Length;
            var tmp = new double[n];
            for (var i = 0; i < n; i++) tmp[i] = y[i] + 0.5 * h * k1[i];
            var k2 = Eval(t + 0.5 * h, tmp);
            for (var i = 0; i < n; i++) tmp[i] = y[i] + 0.5 * h * k2[i];
            var k3 = Eval(t + 0.5 * h, tmp);
            for (var i = 0; i < n; i++) tmp[i] = y[i] + h * k3[i];
            var k4 = Eval(t + h, tmp);
            var r = new double[n];
            for (var i = 0; i < n; i++) r[i] = y[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
            return r;
        }

        private double[] EventValues(double t, double[] y)
        {
            var specs = _options.Events;
            if (specs.IsDefaultOrEmpty) return [];
            var values = new double[specs.Length];
            for (var i = 0; i < values.Length; i++) values[i] = specs[i].Function(t, y);
            return values;
        }

        /// <summary>How many equal parts each step is divided into when the watched functions are sampled along the interpolant looking for sign changes.</summary>
        private const int EventSamples = 8;

        /// <summary>
        /// Records the crossings in the step; returns true when a terminal one ends the run (the run's last point is then the event point). Each watched function
        /// is sampled at the step ends and at interior points of the cubic Hermite interpolant, and every sign change between neighbouring samples is located by
        /// bisection. A pair of crossings closer together than a sample spacing (one-eighth of the step) can still pass unseen, so a step that is long compared
        /// with the event function's variation needs a smaller step.
        /// </summary>
        private bool CheckEvents(double ta, double[] ya, double[] da, double tb, double[] yb, double[] db, ref double[] previous, out string? message)
        {
            message = null;
            var specs = _options.Events;
            if (specs.IsDefaultOrEmpty) return false;
            var current = EventValues(tb, yb);
            var times = new double[EventSamples + 1];
            var states = new double[EventSamples + 1][];
            times[0] = ta; states[0] = ya; times[EventSamples] = tb; states[EventSamples] = yb;
            for (var k = 1; k < EventSamples; k++)
            {
                times[k] = ta + (tb - ta) * k / EventSamples;
                states[k] = OdeSolution.Hermite(ta, tb, ya, yb, da, db, times[k]);
            }
            var found = new List<(int Index, double Time, double[] State)>();
            var samples = new double[EventSamples + 1];
            for (var i = 0; i < specs.Length; i++)
            {
                samples[0] = previous[i];
                samples[EventSamples] = current[i];
                for (var k = 1; k < EventSamples; k++) samples[k] = specs[i].Function(times[k], states[k]);
                for (var k = 0; k < EventSamples; k++)
                {
                    var before = samples[k];
                    var after = samples[k + 1];
                    if (!double.IsFinite(before) || !double.IsFinite(after)) continue;
                    var crosses = before == 0 ? false : (before < 0 && after >= 0) || (before > 0 && after <= 0);
                    if (!crosses) continue;
                    var rising = after > before;
                    if (specs[i].Direction > 0 && !rising) continue;
                    if (specs[i].Direction < 0 && rising) continue;
                    var lo = times[k]; var hi = times[k + 1]; var glo = before;
                    for (var iteration = 0; iteration < 200 && Math.Abs(hi - lo) > 1e-15 * Math.Max(1, Math.Abs(hi)); iteration++)
                    {
                        var mid = 0.5 * (lo + hi);
                        var g = specs[i].Function(mid, OdeSolution.Hermite(ta, tb, ya, yb, da, db, mid));
                        if ((glo < 0 && g >= 0) || (glo > 0 && g <= 0)) hi = mid; else { lo = mid; glo = g; }
                    }
                    var te = 0.5 * (lo + hi);
                    found.Add((i, te, OdeSolution.Hermite(ta, tb, ya, yb, da, db, te)));
                }
            }
            previous = current;
            foreach (var (index, time, state) in found.OrderBy(static f => f.Time))
            {
                var terminal = specs[index].Terminal;
                _events.Add(new(index, time, state, terminal));
                if (terminal)
                {
                    Record(time, state, Eval(time, state));
                    message = $"Stopped at event {index}, t = {time:R}.";
                    return true;
                }
            }
            return false;
        }

        public OdeSolution Adaptive()
        {
            // Dormand-Prince 5(4) with first-same-as-last, the embedded pair behind the standard adaptive integrators.
            double[] c = [0, 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9, 1, 1];
            double[][] a =
            [
                [],
                [1.0 / 5],
                [3.0 / 40, 9.0 / 40],
                [44.0 / 45, -56.0 / 15, 32.0 / 9],
                [19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729],
                [9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656],
                [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84]
            ];
            double[] b5 = [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84, 0];
            double[] b4 = [5179.0 / 57600, 0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100, 1.0 / 40];
            var n = _y.Length;
            var direction = Math.Sign(_t1 - _t0);
            var span = Math.Abs(_t1 - _t0);
            var hMax = span;
            var d = Eval(_t, _y);
            if (!AllFinite(d)) return Finish(OdeTermination.NonFinite, "The right-hand side is not finite at the start.");
            Record(_t, _y, d);
            var previousEvents = EventValues(_t, _y);
            var h = _options.Step > 0 ? Math.Min(_options.Step, hMax) : InitialStep(d, span);
            var k = new double[7][];
            k[0] = d;
            var steps = 0;
            while (direction * (_t1 - _t) > 0)
            {
                if (++steps > _options.MaximumSteps) return Finish(OdeTermination.StepLimit, $"The step limit of {_options.MaximumSteps} was reached at t = {_t:R}; the points so far are incomplete output.");
                if (h < _options.MinimumStep * Math.Max(1, Math.Abs(_t)))
                    return Finish(OdeTermination.StepTooSmall, $"The step shrank below the minimum near t = {_t:R}. This can mean a singularity, blow-up or a problem the method cannot resolve; it is a symptom, not a proof of stiffness. The points so far are incomplete output.");
                var step = Math.Min(h, direction * (_t1 - _t));
                var last = step >= direction * (_t1 - _t) - 1e-15 * Math.Max(1, Math.Abs(_t1));
                var hs = direction * step;
                for (var s = 1; s < 7; s++)
                {
                    var tmp = new double[n];
                    for (var i = 0; i < n; i++)
                    {
                        var sum = 0.0;
                        for (var j = 0; j < s; j++) sum += a[s][j] * k[j][i];
                        tmp[i] = _y[i] + hs * sum;
                    }
                    k[s] = Eval(_t + c[s] * hs, tmp);
                    if (!AllFinite(k[s]))
                    {
                        _rejected++;
                        h = step * 0.25;
                        goto retry;
                    }
                }
                {
                    var ynew = new double[n];
                    var err = 0.0;
                    for (var i = 0; i < n; i++)
                    {
                        var s5 = 0.0; var s4 = 0.0;
                        for (var j = 0; j < 7; j++) { s5 += b5[j] * k[j][i]; s4 += b4[j] * k[j][i]; }
                        ynew[i] = _y[i] + hs * s5;
                        var scale = _options.Tolerance.Absolute + _options.Tolerance.Relative * Math.Max(Math.Abs(_y[i]), Math.Abs(ynew[i]));
                        var e = hs * (s5 - s4) / scale;
                        err += e * e;
                    }
                    err = Math.Sqrt(err / n);
                    if (!AllFinite(ynew)) { _rejected++; h = step * 0.25; goto retry; }
                    if (err <= 1)
                    {
                        _accepted++;
                        _worstError = Math.Max(_worstError, err);
                        var tnew = last ? _t1 : _t + hs;
                        var dnew = k[6];
                        if (CheckEvents(_t, _y, d, tnew, ynew, dnew, ref previousEvents, out var stop)) return Finish(OdeTermination.Event, stop);
                        _t = tnew; _y = ynew; d = dnew; k[0] = k[6];
                        Record(_t, _y, d);
                        var factor = err == 0 ? 5 : Math.Min(5, 0.9 * Math.Pow(err, -0.2));
                        h = step * Math.Max(0.2, factor);
                    }
                    else
                    {
                        _rejected++;
                        h = step * Math.Max(0.2, 0.9 * Math.Pow(err, -0.2));
                        // A step that fails the tolerance and cannot be made smaller is not accepted: the run stops at the last accepted point.
                        if (h < _options.MinimumStep * Math.Max(1, Math.Abs(_t)))
                            return Finish(OdeTermination.StepTooSmall, $"The local error estimate is {err:G3} times the tolerance at the minimum step near t = {_t:R}, so the step cannot be accepted and the step size cannot be reduced further. The points so far are incomplete output.");
                    }
                }
            retry:;
            }
            return Finish(OdeTermination.ReachedEnd, null);
        }

        private double InitialStep(double[] d, double span)
        {
            var norm = Math.Sqrt(d.Sum(static v => v * v) / d.Length);
            var y = Math.Sqrt(_y.Sum(static v => v * v) / _y.Length);
            var h = norm > 1e-12 ? 0.01 * Math.Max(y, 1e-3) / norm : 1e-3 * span;
            return Math.Min(Math.Max(h, 1e-8 * span), span / 10);
        }
    }
}
