using System.Globalization;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The periodic discrete wavelet transform of an even-length signal with an orthogonal filter pair (h, g). One level is aᵢ = Σⱼ hⱼ x_((2i+j) mod n) and
/// dᵢ = Σⱼ gⱼ x_((2i+j) mod n) for i = 0 .. n/2 − 1; synthesis is the transpose, which is the inverse because the transform is orthogonal. A pyramid of J
/// levels transforms the approximation again each time, and the coefficients are laid out as [a_J, d_J, d_(J−1), …, d_1], so that a_J and d_J have n/2^J
/// entries, d_(J−1) has n/2^(J−1), and d_1 has n/2.
/// </summary>
internal static class DiscreteWaveletTransform
{
    internal const int MaximumLength = 4096;

    internal const int MaximumLevels = 12;

    /// <summary>Refuses a length that is odd, or shorter than the filter, at the given level (counted from 1).</summary>
    internal static void RequireLength(int length, int filterLength, int level)
    {
        var where = level == 1 ? "signal length" : $"approximation length at level {level.ToString(CultureInfo.InvariantCulture)}";
        if ((length & 1) == 1)
            throw new SpectralException(SpectralCodes.InvalidLength, $"the {where} {length.ToString(CultureInfo.InvariantCulture)} is odd; the periodic transform halves an even length at every level.");
        if (length < filterLength)
            throw new SpectralException(SpectralCodes.InvalidLength, $"the {where} {length.ToString(CultureInfo.InvariantCulture)} is below the filter length {filterLength.ToString(CultureInfo.InvariantCulture)}; the periodic transform needs a length of at least {filterLength.ToString(CultureInfo.InvariantCulture)} at every level.");
    }

    internal static (double[] Approximation, double[] Detail) Analyze(double[] x, double[] h, double[] g)
    {
        var n = x.Length;
        var a = new double[n / 2];
        var d = new double[n / 2];
        for (var i = 0; i < n / 2; i++)
        {
            double sa = 0, sd = 0;
            for (var j = 0; j < h.Length; j++)
            {
                var value = x[(2 * i + j) % n];
                sa += h[j] * value;
                sd += g[j] * value;
            }
            a[i] = sa;
            d[i] = sd;
        }
        return (a, d);
    }

    internal static double[] Synthesize(double[] a, double[] d, double[] h, double[] g)
    {
        var n = 2 * a.Length;
        var x = new double[n];
        for (var i = 0; i < a.Length; i++)
            for (var j = 0; j < h.Length; j++)
                x[(2 * i + j) % n] += h[j] * a[i] + g[j] * d[i];
        return x;
    }

    /// <summary>The coefficients [a_J, d_J, …, d_1] of a J-level pyramid, and the first-level detail coefficients on their own.</summary>
    internal static (double[] Coefficients, double[] FirstDetail) Forward(double[] x, double[] h, double[] g, int levels)
    {
        var current = x;
        var details = new List<double[]>();
        for (var level = 1; level <= levels; level++)
        {
            RequireLength(current.Length, h.Length, level);
            var (a, d) = Analyze(current, h, g);
            details.Add(d);
            current = a;
        }
        var coefficients = new List<double>(current);
        for (var level = levels - 1; level >= 0; level--) coefficients.AddRange(details[level]);
        return ([.. coefficients], details[0]);
    }

    internal static double[] Inverse(double[] coefficients, double[] h, double[] g, int levels)
    {
        var n = coefficients.Length;
        for (var level = 1; level <= levels; level++)
        {
            var length = n >> (level - 1);
            if (level > 1 && (n % (1 << (level - 1))) != 0)
                throw new SpectralException(SpectralCodes.InvalidLength, $"{n.ToString(CultureInfo.InvariantCulture)} coefficients cannot hold {levels.ToString(CultureInfo.InvariantCulture)} levels: the length is not divisible by 2^{(level - 1).ToString(CultureInfo.InvariantCulture)}.");
            RequireLength(length, h.Length, level);
        }
        if (n % (1 << levels) != 0)
            throw new SpectralException(SpectralCodes.InvalidLength, $"{n.ToString(CultureInfo.InvariantCulture)} coefficients cannot hold {levels.ToString(CultureInfo.InvariantCulture)} levels: the length is not divisible by 2^{levels.ToString(CultureInfo.InvariantCulture)}.");
        var size = n >> levels;
        var current = coefficients[..size];
        var position = size;
        for (var level = levels; level >= 1; level--)
        {
            var detail = coefficients[position..(position + current.Length)];
            position += current.Length;
            current = Synthesize(current, detail, h, g);
        }
        return current;
    }

    internal static double Energy(IEnumerable<double> values) => values.Sum(static v => v * v);
}
