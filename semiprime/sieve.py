"""Segmented semiprime bit sieve.

A number is a semiprime when it has exactly two prime factors counted with
multiplicity, so squares of primes count (9, 25, 49, ...).

For a window ``[a, b)`` we divide out every prime ``p <= isqrt(b - 1)``, keeping
a running count of factors removed and the surviving cofactor. Whatever is left
above 1 has no factor at or below ``isqrt(b - 1)``, and since the number is
below ``b`` it cannot be a product of two such factors, so the cofactor is
itself prime. ``n`` is therefore a semiprime exactly when

    (factors removed) + (1 if cofactor > 1 else 0) == 2

The window is processed in sub-windows so that the 8-byte cofactor array stays
small; only the one-bit-per-integer result is kept for the whole band.
"""

from __future__ import annotations

import numpy as np

from . import bits

DEFAULT_SUB_WINDOW = 1 << 23


def primes_upto(limit: int) -> np.ndarray:
    """Primes <= limit by a plain odds-only sieve of Eratosthenes."""
    if limit < 2:
        return np.empty(0, dtype=np.int64)
    flags = np.ones((limit >> 1) + 1, dtype=bool)  # flags[i] -> 2*i + 1
    flags[0] = False  # 1 is not prime
    for i in range(1, int(limit**0.5) // 2 + 1):
        if flags[i]:
            p = 2 * i + 1
            flags[(p * p) >> 1 :: p] = False

    odd = (np.flatnonzero(flags).astype(np.int64) << 1) + 1
    odd = odd[odd <= limit]
    return np.concatenate((np.array([2], dtype=np.int64), odd))


def semiprime_flags(a: int, b: int, primes: np.ndarray) -> np.ndarray:
    """Bool array of ``is_semiprime`` for the half-open window ``[a, b)``."""
    width = b - a
    if width <= 0:
        return np.zeros(0, dtype=bool)
    rem = np.arange(a, b, dtype=np.int64)
    cnt = np.zeros(width, dtype=np.int8)
    plimit = int((b - 1) ** 0.5) + 1
    for p in primes:
        p = int(p)
        if p > plimit or p * p > b - 1:
            break
        start = ((a + p - 1) // p) * p
        if start < p:
            start = p  # never index 0 or 1: dividing 0 by p never terminates
        idx = np.arange(start - a, width, p, dtype=np.int64)
        while idx.size:
            rem[idx] //= p
            cnt[idx] += 1
            idx = idx[rem[idx] % p == 0]
    flags = ((cnt == 2) & (rem == 1)) | ((cnt == 1) & (rem > 1))
    if a < 4:
        flags[: min(4 - a, width)] = False
    return flags


def sieve_band(
    lo: int, hi: int, sub_window: int = DEFAULT_SUB_WINDOW, primes: np.ndarray | None = None
) -> np.ndarray:
    """Packed semiprime bitset for ``[lo, hi)``. ``lo`` must be byte aligned."""
    if lo % 8:
        raise ValueError("lo must be a multiple of 8, got %d" % lo)
    if primes is None:
        primes = primes_upto(int(max(hi - 1, 1) ** 0.5) + 1)
    out = bits.empty(hi - lo)
    step = (sub_window // 8) * 8
    for a in range(lo, hi, step):
        b = min(a + step, hi)
        bits.set_from_bool(out, a - lo, semiprime_flags(a, b, primes))
    return out


def is_semiprime_slow(n: int) -> bool:
    """Reference implementation by trial division, for tests."""
    if n < 4:
        return False
    count = 0
    m = n
    f = 2
    while f * f <= m and count < 3:
        while m % f == 0:
            m //= f
            count += 1
        f += 1 if f == 2 else 2
    if m > 1:
        count += 1
    return count == 2
