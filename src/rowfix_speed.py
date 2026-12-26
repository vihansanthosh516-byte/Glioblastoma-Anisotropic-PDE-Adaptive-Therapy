"""Windows slows down background python. This turns that off for the calling process only."""
import ctypes
import sys


def full_speed():
    if sys.platform != "win32":
        return False
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    k.GetCurrentProcess.restype = ctypes.c_void_p
    k.SetProcessInformation.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_uint32]
    s = (ctypes.c_uint32 * 3)(1, 1, 0)
    return bool(k.SetProcessInformation(k.GetCurrentProcess(), 4, s, 12))
