"""Square records: the delta progression along n = m**2, scanned over m.

Since m**2 - k**2 = (m-k)(m+k), that product is a semiprime exactly when both
factors are prime: m-k = 1 leaves one prime factor, and a composite factor
leaves three or more. So for a square n the minimal delta is the least k >= 0
with m-k and m+k both prime, which is a Goldbach partition of 2m with maximal
spread, and is A047160(m).

Scanning over m instead of n costs a square root, so m to 10**9 covers n to
10**18. This is the Python reference; the C++ version in cpp/square_records.cpp
produces the same canonical digest.
"""

from __future__ import annotations

import hashlib
import math
import time

import numpy as np

SQUARES_MAGIC = "semiprime-squares-v1"
DEFAULT_MAX_K = 8192

# n = m^2 fits in an unsigned 64-bit integer up to this m. Nothing in this
# module needs that, because Python integers do not overflow, but anything that
# reads an m out of here and squares it in a fixed-width language does.
M_FITS_64 = 4294967295


def odd_prime_flags(lo: int, hi: int) -> tuple[np.ndarray, int]:
    """Primality of the odd numbers in ``[lo, hi)``, plus the first odd covered."""
    a = lo | 1
    if lo <= 1:
        a = 1
    count = max(0, (hi - a + 1) // 2)
    flags = np.ones(count, dtype=bool)
    if a == 1 and count:
        flags[0] = False
    limit = math.isqrt(max(hi - 1, 1)) + 1
    base = np.ones((limit >> 1) + 1, dtype=bool)
    base[0] = False
    for i in range(1, math.isqrt(limit) // 2 + 1):
        if base[i]:
            p = 2 * i + 1
            base[(p * p) >> 1 :: p] = False
    for p in (np.flatnonzero(base) * 2 + 1):
        p = int(p)
        if p < 3 or p * p >= hi:
            continue
        start = max(((a + p - 1) // p) * p, p * p)
        if start % 2 == 0:
            start += p
        if start >= hi:
            continue
        flags[(start - a) // 2 :: p] = False
    return flags, a


def scan_m_range(lo_m: int, hi_m: int, max_k: int = DEFAULT_MAX_K) -> dict:
    """Minimal k for every m in ``[lo_m, hi_m)``, with the record progression."""
    lo_m = max(2, lo_m)
    started = time.perf_counter()
    sieve_lo = max(0, lo_m - max_k - 2)
    flags, base = odd_prime_flags(sieve_lo, hi_m + max_k + 2)

    def odd_prime(v: int) -> bool:
        return bool(flags[(v - base) // 2])

    records: list[tuple[int, int]] = []
    khist: dict[int, int] = {}
    unresolved: list[int] = []
    run = -1
    for m in range(lo_m, hi_m):
        if m < 4:
            found = m in (2, 3)
            k = 0
        else:
            # Only one parity of k can work: m-k = 2 forces m+k = 2m-2, even.
            # The same argument at 3 fixes k mod 3 too, as long as m-k cannot
            # be 3 itself: if m is not a multiple of 3 then k must be, and if m
            # is a multiple of 3 then k must not be. Two residues out of three
            # are dead, so stepping over them is an exact threefold saving.
            step = 2
            k = 1 if m % 2 == 0 else 0
            use_mod3 = m > max_k + 3
            if use_mod3 and m % 3:
                step = 6
                while k % 3:
                    k += 2
            found = False
            while k <= max_k and k + 2 <= m:
                if not (use_mod3 and m % 3 == 0 and k % 3 == 0):
                    if odd_prime(m - k) and odd_prime(m + k):
                        found = True
                        break
                k += step
        if not found:
            unresolved.append(m)
            continue
        khist[k] = khist.get(k, 0) + 1
        if k > run:
            records.append((m, k))
            run = k
    elapsed = time.perf_counter() - started

    payload = {
        "lo_m": lo_m,
        "hi_m": hi_m,
        "max_k": max_k,
        "engine": "python",
        "n_fits_64_bit": hi_m <= M_FITS_64,
        "scanned": hi_m - lo_m,
        "records": [[m, k] for m, k in records],
        "k_histogram": {str(k): v for k, v in sorted(khist.items())},
        "unresolved": len(unresolved),
        "unresolved_m": unresolved[:64],
        "seconds": round(elapsed, 3),
    }
    payload["digest"] = squares_digest(payload)
    accounted = sum(khist.values()) + len(unresolved)
    if accounted != hi_m - lo_m:
        raise AssertionError(
            "m in [%d, %d): %d accounted for, width is %d"
            % (lo_m, hi_m, accounted, hi_m - lo_m)
        )
    return payload


def squares_digest(payload: dict) -> str:
    lines = [
        SQUARES_MAGIC,
        "lo_m %d" % payload["lo_m"],
        "hi_m %d" % payload["hi_m"],
    ]
    lines += ["record %d %d" % (int(m), int(k)) for m, k in payload["records"]]
    lines += [
        "k %d %d" % (int(k), int(v))
        for k, v in sorted(payload["k_histogram"].items(), key=lambda kv: int(kv[0]))
    ]
    lines.append("unresolved %d" % payload["unresolved"])
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def merge_records(parts: list[dict]) -> list[tuple[int, int]]:
    """Filter each window's local records by a running maximum, in m order."""
    out: list[tuple[int, int]] = []
    run = -1
    for part in sorted(parts, key=lambda p: p["lo_m"]):
        for m, k in part["records"]:
            if k > run:
                out.append((int(m), int(k)))
                run = int(k)
    return out
