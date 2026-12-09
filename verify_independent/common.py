"""Shared helpers for the independent verification (written from the paper text only).

- low_priority(): set this process to IDLE priority on Windows and limit BLAS threads.
- parse_row(): '1^2 2^-2 3^4' -> {1: 2, 2: -2, 3: 4}
- pentagonal / partition series as Python integer lists.
"""
import os
import sys
from fractions import Fraction
from math import gcd

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def low_priority():
    if sys.platform == "win32":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x40)  # IDLE_PRIORITY_CLASS


def parse_row(sym):
    e = {}
    for tok in sym.split():
        d, x = tok.split("^")
        d, x = int(d), int(x)
        assert d not in e and x != 0
        e[d] = x
    return dict(sorted(e.items()))


def lcm(a, b):
    return a // gcd(a, b) * b


def weight(e):
    return Fraction(sum(e.values()), 2)


def alpha(e):
    return Fraction(sum(d * x for d, x in e.items()), 24)


def pentagonal(N):
    """Coefficients of (q;q)_inf up to q^N, from Euler's pentagonal number theorem."""
    c = [0] * (N + 1)
    c[0] = 1
    m = 1
    while True:
        p1 = m * (3 * m - 1) // 2
        p2 = m * (3 * m + 1) // 2
        if p1 > N:
            break
        s = -1 if m % 2 else 1
        c[p1] += s
        if p2 <= N:
            c[p2] += s
        m += 1
    return c


def partitions(N):
    """p(0..N) by Euler's recurrence, Python integers."""
    p = [0] * (N + 1)
    p[0] = 1
    pents = []
    m = 1
    while True:
        p1 = m * (3 * m - 1) // 2
        if p1 > N:
            break
        s = 1 if m % 2 else -1
        pents.append((p1, s))
        p2 = m * (3 * m + 1) // 2
        if p2 <= N:
            pents.append((p2, s))
        m += 1
    for n in range(1, N + 1):
        t = 0
        for g, s in pents:
            if g > n:
                break
            t += s * p[n - g]
        p[n] = t
    return p


def eta_power_series(e, N):
    """Coefficients of (x;x)_inf^e up to x^N as Python ints (e any integer), via flint."""
    from flint import fmpz_poly
    if e == 0:
        return [1] + [0] * N
    base = fmpz_poly(pentagonal(N)) if e > 0 else fmpz_poly(partitions(N))
    res = fmpz_poly([1])
    b = base
    k = abs(e)
    while k:
        if k & 1:
            res = res.mul_low(b, N + 1)
        k >>= 1
        if k:
            b = b.mul_low(b, N + 1)
    co = [int(x) for x in res.coeffs()]
    co += [0] * (N + 1 - len(co))
    return co[: N + 1]
