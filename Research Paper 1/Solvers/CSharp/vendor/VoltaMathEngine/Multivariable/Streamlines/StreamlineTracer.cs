using System.Collections.Immutable;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// Traces field lines of a steady planar or spatial field with the adaptive Dormand-Prince 5(4) integrator, the same in two and three dimensions.
/// The state carries the travelled arclength beside the position, so the length budget, the minimum travel before a closed orbit counts and the
/// arclength of every point come from the integrator itself. Backward tracing integrates −v. Fixed-step Euler is not offered: on the rotation
/// field it pushes the radius out by a factor √(1 + h²) every step.
/// <para>
/// Stops: the speed falling below the threshold (a terminal event on |v|), leaving the domain box (terminal events on each face, located by
/// bisection on the interpolant), coming back through the section at the seed — the plane through the seed normal to the flow there — within the
/// return tolerance after the minimum travel, the budget, and the step budget. Event detection samples each step eight times, so a region thinner
/// than one-eighth of a step can still be stepped over.
/// </para>
/// </summary>
public static class StreamlineTracer
{
    public static FieldLine Trace(StreamField field, StreamSeed seed, StopRules? rules = null, NumericalTolerance? tolerance = null)
    {
        var tol = tolerance ?? StopRules.DefaultTolerance;
        var active = (rules ?? StopRules.Default).Resolve(tol, seed.Point);
        if (seed.Point.Length != field.Dimension)
            return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the seed has {seed.Point.Length} coordinates but the field has {field.Dimension}.");
        if (seed.Point.Any(static c => !double.IsFinite(c)))
            return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the seed must be a finite point.");
        if (!(seed.Budget > 0) || !double.IsFinite(seed.Budget))
            return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the budget must be a positive number.");
        if (!(active.SpeedThreshold > 0)) return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the speed threshold must be positive.");
        if (!tol.IsValid) return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the integrator tolerance must be finite and positive.");
        if (active.Domain is { } box && (box.Dimension != field.Dimension || !box.IsValid))
            return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the domain box must have a lower bound below an upper bound for each of the field's {field.Dimension} coordinates.");
        if (active.Domain is { } inside && !inside.Contains(seed.Point))
            return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the seed lies outside the domain box.");
        var start = seed.Point.ToArray();
        var v0 = field.Evaluate(start);
        if (v0 is null) return Refused(seed, active, tol, $"{StreamlineStatus.Seed}: the field is not defined at the seed.");
        if (StreamField.Norm(v0) < active.SpeedThreshold)
            return new([start], [0.0], [0.0], StopReasons.Equilibrium, seed.Direction == SeedDirection.Both ? StopReasons.Equilibrium : null, StreamlineStatus.Numerical,
                seed.Parametrization, tol, active, 0, 1, $"The speed at the seed, {StreamField.Norm(v0):G6}, is below the threshold {active.SpeedThreshold:G6}; the line is the seed alone.");

        Half? forward = seed.Direction is SeedDirection.Forward or SeedDirection.Both ? TraceHalf(field, seed, active, tol, start, v0, +1) : null;
        Half? backward = seed.Direction is SeedDirection.Backward || seed.Direction == SeedDirection.Both && forward!.Reason != StopReasons.ClosedOrbit
            ? TraceHalf(field, seed, active, tol, start, v0, -1) : null;

        var points = new List<double[]>();
        var parameters = new List<double>();
        var lengths = new List<double>();
        if (backward is { } b)
            for (var i = b.Points.Count - 1; i >= (forward is null ? 0 : 1); i--) { points.Add(b.Points[i]); parameters.Add(-b.Parameters[i]); lengths.Add(-b.Lengths[i]); }
        if (forward is { } f)
            for (var i = 0; i < f.Points.Count; i++) { points.Add(f.Points[i]); parameters.Add(f.Parameters[i]); lengths.Add(f.Lengths[i]); }

        var status = StreamlineStatus.Numerical;
        if (forward is not null) status = StreamlineStatus.Weakest(status, forward.Status);
        if (backward is not null) status = StreamlineStatus.Weakest(status, backward.Status);
        var reason = forward?.Reason ?? backward!.Reason;
        var backReason = seed.Direction == SeedDirection.Both ? backward?.Reason : null;
        var notes = new List<string>();
        if (forward?.Note is { } fn) notes.Add(fn);
        if (backward?.Note is { } bn) notes.Add(bn);
        if (seed.Direction == SeedDirection.Both && backward is null) notes.Add("The forward half closed on itself, so the backward half would retrace it and was not followed.");
        return new([.. points], [.. parameters], [.. lengths], reason, backReason, status, seed.Parametrization, tol, active,
            (forward?.Steps ?? 0) + (backward?.Steps ?? 0), (forward?.Evaluations ?? 0) + (backward?.Evaluations ?? 0), notes.Count == 0 ? null : string.Join(" ", notes))
        {
            Forward = forward?.Solution,
            Backward = backward?.Solution,
            ForwardEnd = forward?.End ?? 0,
            BackwardEnd = backward?.End ?? 0,
        };
    }

    private sealed record Half(List<double[]> Points, List<double> Parameters, List<double> Lengths, string Reason, string Status, Func<double, double[]?>? Solution, double End, int Steps, int Evaluations, string? Note);

    private static Half TraceHalf(StreamField field, StreamSeed seed, StopRules rules, NumericalTolerance tol, double[] start, double[] v0, int sign)
    {
        var n = field.Dimension;
        var arclength = seed.Parametrization == LineParametrization.Arclength;
        var speed0 = StreamField.Norm(v0);

        // A seed on a face of the box whose flow (in this direction) leaves the box stops at once: a face event cannot see a crossing that starts at zero.
        if (rules.Domain is { } box)
            for (var i = 0; i < n; i++)
            {
                var slack = 1e-12 * Math.Max(1, box.Upper[i] - box.Lower[i]);
                if (Math.Abs(start[i] - box.Lower[i]) <= slack && sign * v0[i] < 0 || Math.Abs(start[i] - box.Upper[i]) <= slack && sign * v0[i] > 0)
                    return new([start], [0.0], [0.0], StopReasons.Boundary, StreamlineStatus.Numerical, null, 0, 0, 1, "The seed lies on a face of the box and the flow leaves through it.");
            }

        double[] Rhs(double t, double[] y)
        {
            var position = y[..n];
            var v = field.Evaluate(position);
            var d = new double[n + 1];
            if (v is null) { Array.Fill(d, double.NaN); return d; }
            var speed = StreamField.Norm(v);
            if (arclength)
            {
                if (speed == 0) return d;
                for (var i = 0; i < n; i++) d[i] = sign * v[i] / speed;
                d[n] = 1;
            }
            else
            {
                for (var i = 0; i < n; i++) d[i] = sign * v[i];
                d[n] = speed;
            }
            return d;
        }

        var unit = v0.Select(c => sign * c / speed0).ToArray();
        var events = ImmutableArray.CreateBuilder<OdeEventSpec>();
        var conditions = new List<Func<double[], double>>();
        void Add(Func<double[], double> condition, int direction, bool terminal)
        {
            conditions.Add(condition);
            events.Add(new((_, y) => condition(y), direction, terminal));
        }
        Add(y => field.Speed(y[..n]) is var s && double.IsFinite(s) ? s - rules.SpeedThreshold : double.NaN, -1, true);
        if (rules.Domain is { } domain)
            for (var i = 0; i < n; i++)
            {
                var k = i;
                Add(y => y[k] - domain.Lower[k], -1, true);
                Add(y => domain.Upper[k] - y[k], -1, true);
            }
        var sectionIndex = events.Count;
        var minimum = rules.MinimumTravel!.Value;
        double Section(double[] y)
        {
            var h = 0.0;
            for (var i = 0; i < n; i++) h += (y[i] - start[i]) * unit[i];
            return h;
        }
        // The section through the seed normal to the flow there. Before the minimum travel it reads +1, so the switch-on can only fall, and only rising crossings count.
        conditions.Add(Section);
        events.Add(new((_, y) => y[n] < minimum ? 1 : Section(y), +1, false));

        var y0 = new double[n + 1];
        Array.Copy(start, y0, n);
        var options = new OdeOptions(tol, MaximumSteps: rules.MaximumSteps, Events: events.ToImmutable());
        var solution = OdeSolver.Solve(Rhs, 0, y0, seed.Budget, OdeMethod.AdaptiveRk45, options);

        // The state at a local time, integrated at the same tolerance from the last accepted step at or before it. The solver's dense output is a
        // cubic Hermite interpolant, whose error over a long step is far above the tolerance the steps themselves hold.
        // A run that ended on a terminal event ends on an interpolated state, which is not trusted as a starting point.
        var trusted = solution.Termination == OdeTermination.Event ? solution.Times.Length - 2 : solution.Times.Length - 1;
        double[]? State(double t)
        {
            var times = solution.Times;
            var index = times.BinarySearch(t);
            if (index >= 0 && index <= trusted) return (double[])solution.States[index].Clone();
            index = Math.Clamp(index >= 0 ? index : ~index - 1, 0, Math.Max(0, trusted));
            var run = OdeSolver.Solve(Rhs, times[index], solution.States[index], t, OdeMethod.AdaptiveRk45, new OdeOptions(tol, MaximumSteps: rules.MaximumSteps));
            return run.Termination == OdeTermination.ReachedEnd ? run.Final : null;
        }

        // The solver places an event by bisection on that interpolant. Newton's method on the condition along the re-integrated state moves it to
        // where the condition is zero to the integrator's accuracy; the rate is the condition's difference quotient along the flow at that state.
        (double Time, double[] State) Refine(double time, double[] state, Func<double[], double> condition)
        {
            // The event's own state lies on the interpolant, where the condition is zero by construction; start from the integrated state instead.
            if (State(time) is not { } integrated) return (time, state);
            var (t, y) = (time, integrated);
            for (var iteration = 0; iteration < 8; iteration++)
            {
                var value = condition(y);
                var rate = Rhs(t, y);
                var h = 1e-7 * Math.Max(1, y.Take(n).Max(Math.Abs)) / Math.Max(1e-300, StreamField.Norm(rate[..n]));
                var plus = (double[])y.Clone();
                var minus = (double[])y.Clone();
                for (var i = 0; i <= n; i++) { plus[i] += h * rate[i]; minus[i] -= h * rate[i]; }
                var slope = (condition(plus) - condition(minus)) / (2 * h);
                if (!double.IsFinite(value) || !double.IsFinite(slope) || slope == 0) break;
                var next = t - value / slope;
                if (!(next >= 0) || next > seed.Budget || Math.Abs(next - time) > 0.5 * Math.Max(1e-3, time)) break;
                if (State(next) is not { } moved) break;
                var done = Math.Abs(next - t) <= 1e-14 * Math.Max(1, Math.Abs(t));
                (t, y) = (next, moved);
                if (done) break;
            }
            return double.IsFinite(condition(y)) ? (t, y) : (time, state);
        }

        // Whether a state lies on a face of the box with the flow (in this direction) leaving through it.
        bool LeavesBox(double[] y)
        {
            if (rules.Domain is not { } box || field.Evaluate(y[..n]) is not { } v) return false;
            for (var i = 0; i < n; i++)
            {
                var slack = 1e-12 * Math.Max(1, box.Upper[i] - box.Lower[i]);
                if (Math.Abs(y[i] - box.Lower[i]) <= slack && sign * v[i] < 0 || Math.Abs(y[i] - box.Upper[i]) <= slack && sign * v[i] > 0) return true;
            }
            return false;
        }

        // Whether the field fails to be finite and real a relative 1e-6 ahead of a state along the flow.
        bool UndefinedAhead(double[] y)
        {
            var d = Rhs(0, y);
            var norm = StreamField.Norm(d[..n]);
            if (!double.IsFinite(norm) || norm == 0) return !double.IsFinite(norm);
            var delta = 1e-6 * Math.Max(1, y.Take(n).Max(Math.Abs)) / norm;
            var probe = new double[n];
            for (var i = 0; i < n; i++) probe[i] = y[i] + delta * d[i];
            return field.Evaluate(probe) is not { } ahead || !ahead.All(double.IsFinite);
        }

        // Candidate stops: the closed-orbit section crossings within the return tolerance, and the way the run itself ended.
        var candidates = new List<(double Time, string Reason, double[] State)>();
        foreach (var e in solution.Events)
        {
            if (e.Index == sectionIndex)
            {
                if (FieldLine.Distance(e.State[..n], start) > rules.ReturnTolerance!.Value) continue;
                var (t, y) = Refine(e.Time, e.State, conditions[e.Index]);
                candidates.Add((t, StopReasons.ClosedOrbit, y));
            }
            else if (e.Terminal)
            {
                var (t, y) = Refine(e.Time, e.State, conditions[e.Index]);
                candidates.Add((t, e.Index == 0 ? StopReasons.Equilibrium : StopReasons.Boundary, y));
            }
        }
        string? note = null;
        var status = StreamlineStatus.Numerical;
        switch (solution.Termination)
        {
            case OdeTermination.ReachedEnd:
                candidates.Add((solution.FinalTime, StopReasons.Budget, solution.Final));
                // An event whose zero falls exactly on the final time is not reported by the solver; check the end state for a tie directly.
                if (LeavesBox(solution.Final)) candidates.Add((solution.FinalTime, StopReasons.Boundary, solution.Final));
                if (field.Speed(solution.Final[..n]) is var endSpeed && double.IsFinite(endSpeed) && endSpeed <= rules.SpeedThreshold)
                    candidates.Add((solution.FinalTime, StopReasons.Equilibrium, solution.Final));
                break;
            case OdeTermination.StepLimit:
                candidates.Add((solution.FinalTime, StopReasons.StepBudget, solution.Final));
                break;
            case OdeTermination.StepTooSmall:
                // Near the edge of the field's domain (sqrt(x) at x = 0) the steps shrink before any step lands outside it. If the field is not real a
                // short way ahead along the flow, the edge is the cause, and the stop is reported as the field ending, not as a resource limit.
                candidates.Add((solution.FinalTime, UndefinedAhead(solution.Final) ? StopReasons.FieldUndefined : StopReasons.StepTooSmall, solution.Final));
                break;
            case OdeTermination.NonFinite:
                candidates.Add((solution.FinalTime, StopReasons.FieldUndefined, solution.Final));
                break;
            case OdeTermination.InvalidArgument:
                return new([start], [0.0], [0.0], StopReasons.FieldUndefined, StreamlineStatus.Numerical, null, 0, 0, 1, solution.Diagnostic);
        }
        var timeScale = 1e-12 * Math.Max(1, seed.Budget);
        var first = candidates.Min(static c => c.Time);
        var stop = candidates.Where(c => c.Time <= first + timeScale).OrderBy(c => StopReasons.Priority(c.Reason)).First();
        if (stop.Reason == StopReasons.StepBudget)
        {
            status = StreamlineStatus.ResourceLimited;
            note = $"The step budget of {rules.MaximumSteps} step attempts (accepted and rejected) ran out at {(arclength ? "s" : "t")} = {stop.Time:G8}; the line is only the part traced.";
        }
        else if (stop.Reason == StopReasons.StepTooSmall)
        {
            status = StreamlineStatus.ResourceLimited;
            note = $"The integrator could not hold its tolerance above its smallest step at {(arclength ? "s" : "t")} = {stop.Time:G8}.";
        }
        else if (stop.Reason == StopReasons.FieldUndefined) note = $"The field stopped being finite and real near {(arclength ? "s" : "t")} = {stop.Time:G8}.";

        var points = new List<double[]>();
        var parameters = new List<double>();
        var lengths = new List<double>();
        for (var i = 0; i <= trusted && solution.Times[i] < stop.Time; i++)
        {
            points.Add(solution.States[i][..n]);
            parameters.Add(solution.Times[i]);
            lengths.Add(solution.States[i][n]);
        }
        if (parameters.Count == 0 || parameters[^1] < stop.Time)
        {
            points.Add(stop.State[..n]);
            parameters.Add(stop.Time);
            lengths.Add(stop.State[n]);
        }
        return new(points, parameters, lengths, stop.Reason, status, State, stop.Time, solution.Accepted, solution.Evaluations, note);
    }

    private static FieldLine Refused(StreamSeed seed, StopRules rules, NumericalTolerance tol, string diagnostic)
        => new([], [], [], string.Empty, null, diagnostic[..diagnostic.IndexOf(':', diagnostic.IndexOf(':') + 1)], seed.Parametrization, tol, rules, 0, 0, diagnostic);
}
