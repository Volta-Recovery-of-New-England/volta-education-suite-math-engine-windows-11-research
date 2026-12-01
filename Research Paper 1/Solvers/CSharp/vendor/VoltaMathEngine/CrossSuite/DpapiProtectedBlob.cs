// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using System.ComponentModel;
using System.Runtime.InteropServices;
using System.Runtime.Versioning;

namespace Volta.CrossSuite.Client;

/// <summary>
/// Per-user DPAPI wrap/unwrap over <c>crypt32</c>, used to protect a client
/// PKCS#12 blob at rest without adding a NuGet dependency. Current-user scope,
/// no extra entropy. Mirrors the approach already used by VES:ARE's
/// <c>WindowsProtectedCredentialStore</c>.
/// </summary>
[SupportedOSPlatform("windows")]
internal static class DpapiProtectedBlob
{
    public static byte[] Protect(ReadOnlySpan<byte> plaintext)
    {
        var input = plaintext.ToArray();
        try
        {
            return Transform(input, protect: true);
        }
        finally
        {
            Array.Clear(input);
        }
    }

    public static byte[] Unprotect(ReadOnlySpan<byte> ciphertext) => Transform(ciphertext.ToArray(), protect: false);

    private static byte[] Transform(byte[] data, bool protect)
    {
        var inputHandle = GCHandle.Alloc(data, GCHandleType.Pinned);
        try
        {
            var input = new NativeBlob { cbData = data.Length, pbData = inputHandle.AddrOfPinnedObject() };
            var output = default(NativeBlob);
            var ok = protect
                ? CryptProtectData(ref input, null, IntPtr.Zero, IntPtr.Zero, IntPtr.Zero, CryptProtectUiForbidden, ref output)
                : CryptUnprotectData(ref input, IntPtr.Zero, IntPtr.Zero, IntPtr.Zero, IntPtr.Zero, CryptProtectUiForbidden, ref output);
            if (!ok)
                throw new Win32Exception(Marshal.GetLastWin32Error());

            try
            {
                var result = new byte[output.cbData];
                Marshal.Copy(output.pbData, result, 0, output.cbData);
                return result;
            }
            finally
            {
                if (output.pbData != IntPtr.Zero)
                    LocalFree(output.pbData);
            }
        }
        finally
        {
            inputHandle.Free();
        }
    }

    private const int CryptProtectUiForbidden = 0x1;

    [StructLayout(LayoutKind.Sequential)]
    private struct NativeBlob
    {
        public int cbData;
        public IntPtr pbData;
    }

    [DllImport("crypt32.dll", SetLastError = true, CharSet = CharSet.Unicode)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool CryptProtectData(
        ref NativeBlob pDataIn, string? szDataDescr, IntPtr pOptionalEntropy, IntPtr pvReserved,
        IntPtr pPromptStruct, int dwFlags, ref NativeBlob pDataOut);

    [DllImport("crypt32.dll", SetLastError = true, CharSet = CharSet.Unicode)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool CryptUnprotectData(
        ref NativeBlob pDataIn, IntPtr ppszDataDescr, IntPtr pOptionalEntropy, IntPtr pvReserved,
        IntPtr pPromptStruct, int dwFlags, ref NativeBlob pDataOut);

    [DllImport("kernel32.dll", SetLastError = true)]
    private static extern IntPtr LocalFree(IntPtr hMem);
}
