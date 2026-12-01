namespace VoltaMathEngine.Calculus.AutoDiff;

/// <summary>
/// Forward mode: every node carries k tangents, lifted through each operation by the first derivatives in the primitive table. A seed matrix with k
/// columns gives J times those k directions in one sweep.
/// </summary>
internal static class ForwardMode
{
    /// <summary>The tangents of every node; <paramref name="seeds"/>[i] is the k tangents of input i.</summary>
    internal static double[][] Tangents(AdTape tape, double[][] seeds)
    {
        var k = seeds.Length == 0 ? 0 : seeds[0].Length;
        var t = new double[tape.Nodes.Count][];
        var v = tape.Values;
        for (var i = 0; i < t.Length; i++)
        {
            var node = tape.Nodes[i];
            var r = new double[k];
            switch (node.Op)
            {
                case AdOp.Input: Array.Copy(seeds[node.A], r, k); break;
                case AdOp.Constant: break;
                case AdOp.Add: for (var j = 0; j < k; j++) r[j] = t[node.A][j] + t[node.B][j]; break;
                case AdOp.Sub: for (var j = 0; j < k; j++) r[j] = t[node.A][j] - t[node.B][j]; break;
                case AdOp.Neg: for (var j = 0; j < k; j++) r[j] = -t[node.A][j]; break;
                case AdOp.Mul: for (var j = 0; j < k; j++) r[j] = v[node.B] * t[node.A][j] + v[node.A] * t[node.B][j]; break;
                case AdOp.Div: for (var j = 0; j < k; j++) r[j] = (t[node.A][j] - v[i] * t[node.B][j]) / v[node.B]; break;
                case AdOp.PowConst:
                    {
                        var d = PowerFirst(v[node.A], node.Constant);
                        for (var j = 0; j < k; j++) r[j] = t[node.A][j] == 0 ? 0 : d * t[node.A][j];
                        break;
                    }
                case AdOp.Unary:
                    {
                        var d = node.Primitive!.First(v[node.A]);
                        for (var j = 0; j < k; j++) r[j] = t[node.A][j] == 0 ? 0 : d * t[node.A][j];
                        break;
                    }
                case AdOp.Max or AdOp.Min: Array.Copy(t[Chosen(tape, node)], r, k); break;
                case AdOp.Implicit:
                    {
                        var data = node.Implicit!;
                        var innerSeeds = new double[tape.InputCount + 1][];
                        for (var input = 0; input < tape.InputCount; input++) innerSeeds[input] = seeds[input];
                        innerSeeds[^1] = new double[k];
                        var dF = Tangents(data.Inner, innerSeeds)[data.Inner.Outputs[0]];
                        for (var j = 0; j < k; j++) r[j] = -dF[j] / data.Fy;
                        break;
                    }
            }
            t[i] = r;
        }
        return t;
    }

    /// <summary>The Jacobian of the outputs times the seed directions: rows are outputs, columns are seeds.</summary>
    internal static double[][] Jvp(AdTape tape, double[][] seeds)
    {
        var t = Tangents(tape, seeds);
        return [.. tape.Outputs.Select(o => t[o])];
    }

    /// <summary>Identity seeds: one sweep with n tangents gives the whole Jacobian.</summary>
    internal static double[][] Identity(int n)
    {
        var seeds = new double[n][];
        for (var i = 0; i < n; i++) { seeds[i] = new double[n]; seeds[i][i] = 1; }
        return seeds;
    }

    /// <summary>The first argument wins a tie, which is the documented one-sided convention.</summary>
    internal static int Chosen(AdTape tape, AdNode node)
    {
        var (a, b) = (tape.Values[node.A], tape.Values[node.B]);
        return node.Op == AdOp.Max ? (a >= b ? node.A : node.B) : (a <= b ? node.A : node.B);
    }

    internal static double PowerFirst(double u, double c) => c == 0 ? 0 : c == 1 ? 1 : c * Math.Pow(u, c - 1);

    internal static double PowerSecond(double u, double c) => c == 0 || c == 1 ? 0 : c == 2 ? 2 : c * (c - 1) * Math.Pow(u, c - 2);
}

/// <summary>A value with one tangent, used to run the reverse sweep forward-over-reverse for Hessian-vector products.</summary>
internal readonly record struct Dual(double V, double T)
{
    public static Dual operator +(Dual a, Dual b) => new(a.V + b.V, a.T + b.T);
    public static Dual operator -(Dual a, Dual b) => new(a.V - b.V, a.T - b.T);
    public static Dual operator -(Dual a) => new(-a.V, -a.T);
    public static Dual operator *(Dual a, Dual b) => new(a.V * b.V, a.T * b.V + a.V * b.T);
    public static Dual operator /(Dual a, Dual b) => new(a.V / b.V, (a.T * b.V - a.V * b.T) / (b.V * b.V));
}

/// <summary>
/// Reverse mode: the tape is swept backward, and each adjoint rule is the transpose of the forward tangent rule from the same table. The sweep runs in
/// <see cref="Dual"/> arithmetic: with no direction the tangent parts stay zero and the values are the gradient; with a direction v the tangent parts are
/// the Hessian times v (forward-over-reverse, using the second derivatives in the table).
/// </summary>
internal static class ReverseMode
{
    internal static double[] Gradient(AdTape tape, int output = 0) => [.. Sweep(tape, Seed(tape, output), null).Select(static d => d.V)];

    internal static double[] HessianVector(AdTape tape, double[] direction, int output = 0) => [.. Sweep(tape, Seed(tape, output), direction).Select(static d => d.T)];

    private static double[] Seed(AdTape tape, int output)
    {
        var w = new double[tape.Outputs.Count];
        w[output] = 1;
        return w;
    }

    /// <summary>wᵀJ for the output seed w, with the tangent parts holding (∇²(wᵀf)) v when a direction v is given. Aliased uses of a node add.</summary>
    internal static Dual[] Sweep(AdTape tape, double[] w, double[]? direction)
    {
        var count = tape.Nodes.Count;
        double[]? tangent = null;
        if (direction is not null)
        {
            var seeds = direction.Select(static d => new[] { d }).ToArray();
            tangent = [.. ForwardMode.Tangents(tape, seeds).Select(static t => t[0])];
        }
        Dual Val(int i) => new(tape.Values[i], tangent?[i] ?? 0);
        var adjoint = new Dual[count];
        for (var o = 0; o < tape.Outputs.Count; o++) adjoint[tape.Outputs[o]] += new Dual(w[o], 0);
        for (var i = count - 1; i >= 0; i--)
        {
            var a = adjoint[i];
            if (a.V == 0 && a.T == 0) continue;
            var node = tape.Nodes[i];
            switch (node.Op)
            {
                case AdOp.Input or AdOp.Constant: break;
                case AdOp.Add: adjoint[node.A] += a; adjoint[node.B] += a; break;
                case AdOp.Sub: adjoint[node.A] += a; adjoint[node.B] -= a; break;
                case AdOp.Neg: adjoint[node.A] -= a; break;
                case AdOp.Mul: adjoint[node.A] += a * Val(node.B); adjoint[node.B] += a * Val(node.A); break;
                case AdOp.Div:
                    {
                        var b = Val(node.B);
                        adjoint[node.A] += a / b;
                        adjoint[node.B] -= a * Val(i) / b;
                        break;
                    }
                case AdOp.PowConst:
                    {
                        var u = Val(node.A);
                        var d = new Dual(ForwardMode.PowerFirst(u.V, node.Constant), ForwardMode.PowerSecond(u.V, node.Constant) * u.T);
                        adjoint[node.A] += a * d;
                        break;
                    }
                case AdOp.Unary:
                    {
                        var u = Val(node.A);
                        var p = node.Primitive!;
                        var d = new Dual(p.First(u.V), u.T == 0 ? 0 : p.Second(u.V) * u.T);
                        adjoint[node.A] += a * d;
                        break;
                    }
                case AdOp.Max or AdOp.Min: adjoint[ForwardMode.Chosen(tape, node)] += a; break;
                case AdOp.Implicit:
                    {
                        if (direction is not null)
                            throw new AdException($"{AdCodes.UnsupportedPrimitive}: a Hessian through implicitroot needs second-order implicit differentiation, which has no rule here.");
                        var data = node.Implicit!;
                        var g = Gradient(data.Inner);
                        for (var input = 0; input < tape.InputCount; input++) adjoint[input] += new Dual(-a.V * g[input] / data.Fy, 0);
                        break;
                    }
            }
        }
        return adjoint[..tape.InputCount];
    }
}

/// <summary>
/// Taylor mode: every node carries the jet of t ↦ node(x + t v) through degree d, from the recurrences in the primitive table. Kinks, ties and
/// branch points at the expansion point are refused, since no series exists there.
/// </summary>
internal static class TaylorMode
{
    internal const int MaximumDegree = 200;

    internal static double[][] Propagate(AdTape tape, double[][] inputJets, int degree)
    {
        if (degree > MaximumDegree) throw new AdException($"{AdCodes.ResourceLimited}: degree {degree} is above the limit of {MaximumDegree}.");
        var length = degree + 1;
        var jets = new double[tape.Nodes.Count][];
        var v = tape.Values;
        for (var i = 0; i < jets.Length; i++)
        {
            var node = tape.Nodes[i];
            jets[i] = node.Op switch
            {
                AdOp.Input => inputJets[node.A],
                AdOp.Constant => Jet.Constant(node.Constant, length),
                AdOp.Add => Jet.Add(jets[node.A], jets[node.B]),
                AdOp.Sub => Jet.Sub(jets[node.A], jets[node.B]),
                AdOp.Neg => Jet.Scale(jets[node.A], -1),
                AdOp.Mul => Jet.Mul(jets[node.A], jets[node.B]),
                AdOp.Div => Jet.Div(jets[node.A], jets[node.B]),
                AdOp.PowConst => Jet.Pow(jets[node.A], node.Constant),
                AdOp.Unary => UnaryJet(node.Primitive!, jets[node.A]),
                AdOp.Max or AdOp.Min => v[node.A] == v[node.B] && tape.Depends[i]
                    ? throw new AdException($"{(node.Op == AdOp.Max ? "max" : "min")} is at a tie at the expansion point, where it has no Taylor series; the series is not claimed.")
                    : (double[])jets[ForwardMode.Chosen(tape, node)].Clone(),
                AdOp.Implicit => ImplicitJet(tape, i, inputJets, degree),
                _ => throw new InvalidOperationException(),
            };
            if (jets[i].Any(static c => !double.IsFinite(c)))
                throw new AdException($"{AdCodes.ResourceLimited}: a Taylor coefficient overflowed double precision by degree {degree}; ask for a lower degree.");
        }
        return [.. tape.Outputs.Select(o => jets[o])];
    }

    private static double[] UnaryJet(AdPrimitive primitive, double[] u)
    {
        if (primitive.Kink(u[0]) is { } kink && u.Skip(1).Any(static c => c != 0))
            throw new AdException($"{primitive.Name} is not analytic at the expansion point ({kink.Split(';')[0]}), so the series is not claimed.");
        return primitive.Taylor(u);
    }

    private static double[] ImplicitJet(AdTape tape, int index, double[][] inputJets, int degree)
    {
        if (degree > 1)
            throw new AdException($"{AdCodes.UnsupportedPrimitive}: Taylor coefficients of implicitroot above degree 1 need a series root solve, which has no rule here.");
        var data = tape.Nodes[index].Implicit!;
        var y = tape.Values[index];
        if (degree == 0) return [y];
        var seeds = new double[tape.InputCount + 1][];
        for (var input = 0; input < tape.InputCount; input++) seeds[input] = [inputJets[input][1]];
        seeds[^1] = [0];
        var dF = ForwardMode.Tangents(data.Inner, seeds)[data.Inner.Outputs[0]][0];
        return [y, -dF / data.Fy];
    }

    /// <summary>The normalized coefficients of t ↦ f(x + t v) through degree d, for every output.</summary>
    internal static double[][] Directional(AdTape tape, IReadOnlyList<double> point, IReadOnlyList<double> direction, int degree)
    {
        var inputs = new double[point.Count][];
        for (var i = 0; i < inputs.Length; i++)
        {
            inputs[i] = new double[degree + 1];
            inputs[i][0] = point[i];
            if (degree >= 1) inputs[i][1] = direction[i];
        }
        return Propagate(tape, inputs, degree);
    }
}
