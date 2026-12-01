using System.Diagnostics;
using System.Globalization;
using VoltaMathEngine.NumberTheory.Research.Frontier;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
var sw = Stopwatch.StartNew();
string task = args.Length > 0 ? args[0].ToUpperInvariant() : string.Empty;
string[] rest = args.Skip(1).ToArray();
switch (task)
{
    case "R16.2":
        PierceLengthFrontier.Run(rest);
        break;
    case "R10.2":
        DerivativeFrontier.Trajectories(rest);
        break;
    case "R10.3":
        DerivativeFrontier.Antiderivatives(rest);
        break;
    case "R10.4":
        DerivativeFrontier.DifferentialEquations(rest);
        break;
    case "R13.3":
        RecordFrontier.Run(rest);
        break;
    case "R10.6C":
        PastenComplete.Run(rest);
        break;
    case "R10.6E":
        PastenCompleteSplit.Run(rest);
        break;
    case "R10.6E-COUNT":
        PastenCountL.Run(rest);
        break;
    case "R10.6D":
        PastenCompleteSeg.Run(rest);
        break;
    case "R10.6S":
        PastenSlice.Run(rest);
        break;
    case "R10.6B":
        PastenBracket.Run(rest);
        break;
    case "R10.6R":
        PastenFrontier.RunRegression(rest);
        break;
    case "R10.6V":
        PastenVerify.Run(rest);
        break;
    case "R10.6W":
        PastenFrontier.RunWide(rest);
        break;
    case "R10.6":
        PastenFrontier.Run(rest);
        break;
    default:
        Console.WriteLine("usage: frontier <R16.2|R10.2|R10.3|R10.4|R13.3|R10.6> [options]");
        return 1;
}

Console.WriteLine($"elapsed {sw.Elapsed.TotalSeconds:F1} s");
return 0;
