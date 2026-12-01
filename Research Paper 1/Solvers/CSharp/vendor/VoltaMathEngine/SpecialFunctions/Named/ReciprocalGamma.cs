namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>ln|Γ(x)| and 1/Γ(x) for real x to about 1e-16 relative accuracy, used by the series that need 1/Γ at many points (the Mittag-Leffler series).</summary>
internal static class ReciprocalGamma
{
    /// <summary>ln Γ(x) for x ≥ 0.5: the Stirling series (terms through x^-13) from x ≥ 12, and the recurrence up to 12 below that.</summary>
    internal static double LogGamma(double x)
    {
        var shift = 0.0;
        while (x < 12)
        {
            shift += Math.Log(x);
            x += 1;
        }
        var inverse = 1 / x;
        var inverse2 = inverse * inverse;
        var series = inverse * (1.0 / 12 - inverse2 * (1.0 / 360 - inverse2 * (1.0 / 1260 - inverse2 * (1.0 / 1680 - inverse2 * (1.0 / 1188 - inverse2 * (691.0 / 360360 - inverse2 / 156))))));
        return (x - 0.5) * Math.Log(x) - x + 0.9189385332046727418 + series - shift;
    }

    /// <summary>sin(πx), with x reduced modulo 2 first so that the product πx is not rounded for large |x|.</summary>
    internal static double SinPi(double x)
    {
        var r = Math.IEEERemainder(x, 2);
        return Math.Sin(Math.PI * r);
    }

    /// <summary>1/Γ(x) as a sign (0 at a pole of Γ) and the natural log of its magnitude.</summary>
    internal static (int Sign, double Log) Log(double x)
    {
        if (x <= 0 && x == Math.Floor(x)) return (0, double.NegativeInfinity);
        if (x >= 0.5) return (1, -LogGamma(x));
        var sine = SinPi(x);
        return (Math.Sign(sine), Math.Log(Math.Abs(sine)) + LogGamma(1 - x) - Math.Log(Math.PI));
    }

    /// <summary>1/Γ(x).</summary>
    internal static double Value(double x)
    {
        var (sign, log) = Log(x);
        return sign == 0 ? 0 : sign * Math.Exp(log);
    }
}
