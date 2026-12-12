"""One segment of work, end to end, with its invariants checked.

A segment is sieved over ``[lo - lookback, hi)`` and scanned over ``[lo, hi)``.
Nothing outside that window is needed, which is what makes the band resumable.
"""

from __future__ import annotations

import math
import os
import time

from . import bits, digest, scan, sieve


def run_segment(
    lo: int,
    hi: int,
    lookback: int,
    sub_window: int = sieve.DEFAULT_SUB_WINDOW,
    chunk: int = scan.DEFAULT_CHUNK,
) -> dict:
    """Compute one segment and return its payload, with invariants asserted."""
    bits_lo = max(0, (lo - lookback) & ~7)
    started = time.perf_counter()
    bitset = sieve.sieve_band(bits_lo, hi, sub_window=sub_window)
    sieved = time.perf_counter()
    result = scan.scan_range(bitset, bits_lo, lo, hi, lookback, chunk=chunk)
    finished = time.perf_counter()

    width = hi - lo
    counted = result.counted
    if counted != width:
        raise AssertionError(
            "segment [%d, %d): buckets account for %d numbers, width is %d"
            % (lo, hi, counted, width)
        )
    semiprimes = bits.count_range(bitset, bits_lo, lo, hi)
    zero_bucket = result.histogram.get(0, 0)
    if zero_bucket != semiprimes:
        raise AssertionError(
            "segment [%d, %d): zero bucket is %d, the sieve holds %d semiprimes"
            % (lo, hi, zero_bucket, semiprimes)
        )

    payload = {
        "lo": lo,
        "hi": hi,
        "lookback": lookback,
        "engine": "python",
        "histogram": {str(k): v for k, v in sorted(result.histogram.items())},
        "members": {str(k): v[:15] for k, v in sorted(result.members.items())},
        "exceptions": result.exceptions,
        "deep": result.deep,
        "records": [[n, d] for n, d in result.records],
        "max_delta": result.max_delta,
        "semiprimes": semiprimes,
        "seconds": round(finished - started, 3),
        "sieve_seconds": round(sieved - started, 3),
        "scan_seconds": round(finished - sieved, 3),
    }
    payload["digest"] = digest.digest_of_scan(result)
    return payload


def delta_for(n: int, lookback: int | None = None) -> dict:
    """The engine's own answer for a single n, through the same sieve and scan.

    Used by the independent verifier as the thing to disagree with.
    """
    if lookback is None:
        lookback = min(n, 4_000_000)
    bits_lo = max(0, (n - lookback) & ~7)
    bitset = sieve.sieve_band(bits_lo, n + 1)
    result = scan.scan_range(bitset, bits_lo, n, n + 1, lookback, chunk=1)
    if result.exceptions:
        return {"n": n, "delta": -1, "reason": "no delta exists"}
    if result.deep:
        return {"n": n, "delta": None, "reason": "beyond lookback"}
    return {"n": n, "delta": result.max_delta}


def band_semiprime_count(hi: int, sub_window: int = sieve.DEFAULT_SUB_WINDOW) -> int:
    """How many semiprimes are below ``hi``; for the published-table check."""
    primes = sieve.primes_upto(math.isqrt(max(hi - 1, 1)) + 1)
    total = 0
    step = (sub_window // 8) * 8
    for a in range(0, hi, step):
        b = min(a + step, hi)
        total += int(sieve.semiprime_flags(a, b, primes).sum())
    return total
