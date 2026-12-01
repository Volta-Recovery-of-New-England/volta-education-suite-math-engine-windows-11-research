namespace VoltaMathEngine.LinearAlgebra;

public static partial class DenseSpectral
{
    private static readonly double[] PadeCoefficients =
    [
        64764752532480000.0, 32382376266240000.0, 7771770303897600.0, 1187353796428800.0, 129060195264000.0, 10559470521600.0, 670442572800.0,
        33522128640.0, 1323241920.0, 40840800.0, 960960.0, 16380.0, 182.0, 1.0,
    ];

    /// <summary>
    /// Matrix exponential by the degree 13 Pade approximant with scaling and squaring (Higham 2005). It shares no code with the Taylor route in
    /// <see cref="Exponential"/>: the approximant is a rational function solved against, so the two agree only when both are right.
    /// </summary>
    public static LinearOutcome<MatrixFunctionResult> ExponentialPade(DenseMatrix a)
    {
        const string method = "expm-pade13";
        if (!a.IsSquare) return LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.NotSquare, method, "Only square matrices have a matrix exponential.");
        if (!double.IsFinite(a.NormInfinity())) return LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.InvalidArgument, method, "The matrix has a nonfinite entry.");
        var value = PadeCore(a);
        var inverse = PadeCore(-1.0 * a);
        if (value is null || inverse is null) return LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.NoConvergence, method, "The Pade denominator was singular.");
        var error = (value * inverse - DenseMatrix.Identity(a.Rows)).FrobeniusNorm();
        return LinearOutcome<MatrixFunctionResult>.Ok(new(value, "exp", "pade-13-scaling-and-squaring", error), method, LinearExactness.Numerical, error);
    }

    private static DenseMatrix? PadeCore(DenseMatrix a)
    {
        var n = a.Rows;
        const double theta13 = 5.371920351148152;
        var norm = a.Transpose().NormInfinity();
        var squarings = norm <= theta13 ? 0 : (int)Math.Ceiling(Math.Log2(norm / theta13));
        var scaled = Math.Pow(2, -squarings) * a;
        var c = PadeCoefficients;
        var identity = DenseMatrix.Identity(n);
        var a2 = scaled * scaled;
        var a4 = a2 * a2;
        var a6 = a4 * a2;
        var uInner = a6 * (c[13] * a6 + c[11] * a4 + c[9] * a2) + c[7] * a6 + c[5] * a4 + c[3] * a2 + c[1] * identity;
        var u = scaled * uInner;
        var vInner = a6 * (c[12] * a6 + c[10] * a4 + c[8] * a2) + c[6] * a6 + c[4] * a4 + c[2] * a2 + c[0] * identity;
        var solved = (vInner - u).SolveMany(vInner + u);
        if (!solved.IsOk) return null;
        var value = solved.Value!;
        for (var i = 0; i < squarings; i++) value *= value;
        return value;
    }
}
