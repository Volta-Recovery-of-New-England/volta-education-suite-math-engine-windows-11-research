using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

internal static partial class DynamicsControlOperations
{
    private static (LieEquation Equation, string X, string Y) LieInput(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "independent variable");
        var y = Variable(call.Arguments[2], "dependent variable");
        if (x == y) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the independent and dependent variables must be different.");
        return (LieSymmetry.Equation(call.Arguments[0], x, y), x, y);
    }

    private static void AddBranch(List<string> notes, LieEquation equation)
    {
        if (equation.Branch is { } branch) notes.Add(branch);
    }

    private static SymbolicResult LieCheckCall(FunctionExpression call)
    {
        var (equation, x, y) = LieInput(call);
        var check = LieSymmetry.Check(equation.Omega, x, y, call.Arguments[3], call.Arguments[4]);
        var notes = new List<string>
        {
            $"The answer is the residual η_x + (η_y − ξ_x)ω − ξ_y ω² − ξω_x − ηω_y of the linearized symmetry condition, with {y}′ = ω = {VariationalAlgebra.Text(equation.Omega)} already substituted.",
        };
        AddBranch(notes, equation);
        var status = ApproximationStatus.Exact;
        switch (check.Symmetry)
        {
            case true:
                notes.Add("Symmetry: the residual is identically zero, so X generates a one-parameter group that maps solutions to solutions.");
                break;
            case false:
                notes.Add("Not a symmetry: the residual is not identically zero.");
                break;
            default:
                status = ApproximationStatus.Unverified;
                notes.Add($"{DynamicsControlCodes.Unverified}: whether the residual is identically zero was not decided, so no symmetry is claimed.");
                break;
        }
        return Report(LieCheckName, check.Residual, status, notes);
    }

    private static SymbolicResult LieSearchCall(FunctionExpression call)
    {
        var (equation, x, y) = LieInput(call);
        var degree = call.Arguments.Length > 3 ? Count(call.Arguments[3], "degree", 0) : 2;
        var result = LieSymmetry.Search(equation.Omega, x, y, degree);
        var verified = result.Generators.Where(static g => g.Verified == true).ToArray();
        if (verified.Length == 0)
            throw new DynamicsStop(DynamicsControlCodes.NoneInAnsatz, $"no symmetry has ξ and η polynomials of degree at most {degree} in {x} and {y}. This does not mean the equation has no symmetry: every first-order equation has infinitely many, and they may lie outside the ansatz.");
        if (verified.Length > 16)
            throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the family has {verified.Length} basis generators and a table shows at most 16; lower the degree.");
        var notes = new List<string>
        {
            $"Each row is a generator [ξ, η] of X = ξ∂{x} + η∂{y}; the rows are a basis, and every linear combination with constant coefficients is also a symmetry.",
            $"The search covers every generator with ξ and η polynomials of degree at most {degree}: {result.Unknowns} unknown coefficients, solved exactly over the rationals, so no symmetry of that form is missed. Each basis generator was checked again by its own residual.",
        };
        AddBranch(notes, equation);
        var trivial = verified.Count(static g => g.Trivial);
        if (trivial > 0)
            notes.Add($"{trivial} of the generators {(trivial == 1 ? "is" : "are")} trivial: η = ξω, so X is tangent to the solution curves and gives no reduction.");
        var parameters = Ex.FreeSymbols(equation.Omega).Where(s => s != x && s != y).OrderBy(static s => s, StringComparer.Ordinal).ToArray();
        if (parameters.Length > 0)
            notes.Add($"The parameter{(parameters.Length == 1 ? "" : "s")} {string.Join(", ", parameters)} {(parameters.Length == 1 ? "is" : "are")} treated as symbols, so each symmetry found holds for every value; one that exists only for a special value is not found.");
        var entries = verified.SelectMany(static g => new[] { g.Xi, g.Eta });
        return Report(LieSearchName, new MatrixExpression(verified.Length, 2, entries), ApproximationStatus.Exact, notes);
    }

    private static SymbolicResult LieSolveCall(FunctionExpression call)
    {
        var (equation, x, y) = LieInput(call);
        var reduction = LieSymmetry.Solve(equation.Omega, x, y, call.Arguments[3], call.Arguments[4]);
        ExpressionNode answer = reduction.Explicit is { } explicitSolution
            ? new BinaryExpression("=", Ex.Sym(y), explicitSolution)
            : new BinaryExpression("=", reduction.Invariant, Ex.Sym(LieSymmetry.ConstantName));
        var notes = new List<string>
        {
            $"Canonical coordinates r = {VariationalAlgebra.Text(reduction.R)} and s = {VariationalAlgebra.Text(reduction.S)}, with X(r) = 0 and X(s) = 1 checked; {reduction.Route}. They are valid where X is not zero.",
        };
        AddBranch(notes, equation);
        if (reduction.Degenerate)
            notes.Add("In these coordinates dr/dx = 0 along every solution, so r is a first integral and the solutions are the curves r = C.");
        else
            notes.Add($"The reduced equation is ds/dr = {VariationalAlgebra.Text(reduction.Reduced!)}, so s = {VariationalAlgebra.Text(reduction.Quadrature!)} + C, which gives the solution {VariationalAlgebra.Text(reduction.Invariant)} = C.");
        if (reduction.Explicit is not null)
            notes.Add($"Solved for {y}, the solution {y} = {VariationalAlgebra.Text(reduction.Explicit)} was checked by substitution into {y}′ = ω.");
        var status = ApproximationStatus.Exact;
        if (reduction.Verified == true)
        {
            notes.Add($"Verified: the curves {VariationalAlgebra.Text(reduction.Invariant)} = C satisfy −F_x/F_y = ω identically. Solutions on which X vanishes, or that no value of C gives, may exist besides this family.");
        }
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"{DynamicsControlCodes.Unverified}: the reduced solution was not confirmed to satisfy the original equation on substitution.");
        }
        return Report(LieSolveName, answer, status, notes);
    }
}
