using System.Text.RegularExpressions;

namespace VoltaMathEngine.Application;

/// <summary>Validates the shape of a user-supplied or host-issued pairing token without authorizing it.</summary>
public static partial class CalculatorKeyContract
{
    public const int MaxLength = 512;
    public const string Format = "host-issued pairing token";

    [GeneratedRegex(@"\AVES-[A-Z0-9]{5}-[A-Z0-9]{5}\z", RegexOptions.CultureInvariant)]
    private static partial Regex LegacyPattern();

    public static string Normalize(string? key) => (key ?? string.Empty).Trim();

    public static bool IsValid(string? token)
    {
        var value = Normalize(token ?? string.Empty);
        return value.Length is > 0 and <= MaxLength
            && value.All(character => !char.IsControl(character) && !char.IsWhiteSpace(character));
    }

    public static bool IsLegacyFormat(string? token) => LegacyPattern().IsMatch(Normalize(token ?? string.Empty).ToUpperInvariant());
}