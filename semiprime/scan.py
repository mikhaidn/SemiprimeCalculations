"""The delta scan: for each n, the smallest delta >= 0 with n - delta**2 semiprime.

Delta is the outer loop and n runs sequentially inside a chunk, so the reads
into the semiprime bitset walk forward instead of jumping. The set of n still
unresolved shrinks fast (about 17% of all n are resolved at delta 0), so later
passes are cheap.

The lookback is the only thing that couples one segment to the one before it.
The largest delta ever needed is 369 at 2**28 and 525 at 2**30, so delta**2
stays under about 276,000; a lookback window of a few million is generous by
three orders of magnitude.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import bits

DEFAULT_CHUNK = 1 << 20
MEMBERS_KEPT = 15


@dataclass
class ScanResult:
    lo: int
    hi: int
    histogram: dict[int, int] = field(default_factory=dict)
    members: dict[int, list[int]] = field(default_factory=dict)
    exceptions: list[int] = field(default_factory=list)
    deep: list[int] = field(default_factory=list)
    records: list[tuple[int, int]] = field(default_factory=list)

    @property
    def max_delta(self) -> int:
        return max(self.histogram) if self.histogram else -1

    @property
    def counted(self) -> int:
        return sum(self.histogram.values()) + len(self.exceptions) + len(self.deep)


def scan_range(
    bitset: np.ndarray,
    bits_lo: int,
    start: int,
    end: int,
    lookback: int,
    chunk: int = DEFAULT_CHUNK,
) -> ScanResult:
    """Scan ``[start, end)`` against a semiprime bitset covering ``[bits_lo, end)``."""
    if start - lookback < bits_lo and bits_lo != 0:
        raise ValueError("bitset starts at %d, need %d" % (bits_lo, start - lookback))
    max_delta = math.isqrt(lookback)
    res = ScanResult(lo=start, hi=end)
    running_max = -1
    for c0 in range(start, end, chunk):
        c1 = min(c0 + chunk, end)
        nums = np.arange(c0, c1, dtype=np.int64)
        delta_of = np.full(c1 - c0, -1, dtype=np.int64)
        delta = 0
        while nums.size:
            d2 = delta * delta
            cand = nums - d2
            # Once n - delta**2 drops below 4 no larger delta can help either.
            alive = cand >= 4
            if not alive.all():
                res.exceptions.extend(int(x) for x in nums[~alive])
                nums = nums[alive]
                cand = cand[alive]
                if nums.size == 0:
                    break
            if delta > max_delta:
                res.deep.extend(int(x) for x in nums)
                break
            hit = bits.get(bitset, bits_lo, cand)
            n_hit = int(hit.sum())
            if n_hit:
                found = nums[hit]
                res.histogram[delta] = res.histogram.get(delta, 0) + n_hit
                kept = res.members.setdefault(delta, [])
                if len(kept) < MEMBERS_KEPT:
                    kept.extend(int(x) for x in found[: MEMBERS_KEPT - len(kept)])
                delta_of[found - c0] = delta
                nums = nums[~hit]
            delta += 1
        # Records are the n whose delta beats every smaller n before it. A
        # record for the whole band is always a record inside its own segment,
        # so segments stay independent and merging only has to filter again.
        # prev[i] is the largest delta seen before n = c0 + i, carrying the
        # running maximum in from the chunks already done.
        prev = np.maximum.accumulate(np.concatenate(([running_max], delta_of)))[:-1]
        for i in np.flatnonzero(delta_of > prev):
            res.records.append((int(c0 + i), int(delta_of[i])))
        if delta_of.size:
            running_max = max(running_max, int(delta_of.max()))
    res.exceptions.sort()
    res.deep.sort()
    return res


def smallest_delta_slow(n: int) -> int:
    """Reference implementation for tests; -1 when no delta works."""
    from .sieve import is_semiprime_slow

    delta = 0
    while n - delta * delta >= 4:
        if is_semiprime_slow(n - delta * delta):
            return delta
        delta += 1
    return -1


def delta_array(
    bitset: np.ndarray, bits_lo: int, start: int, end: int, lookback: int
) -> np.ndarray:
    """The minimal delta for every n in ``[start, end)``, -1 where none exists.

    For small ranges only: this keeps one entry per n, where ``scan_range`` keeps
    only counts. It is what the b-file writer and the per-n spot checks use.
    """
    max_delta = math.isqrt(lookback)
    out = np.full(end - start, -1, dtype=np.int64)
    nums = np.arange(start, end, dtype=np.int64)
    delta = 0
    while nums.size and delta <= max_delta:
        cand = nums - delta * delta
        alive = cand >= 4
        nums, cand = nums[alive], cand[alive]
        if nums.size == 0:
            break
        hit = bits.get(bitset, bits_lo, cand)
        if hit.any():
            out[nums[hit] - start] = delta
            nums = nums[~hit]
        delta += 1
    return out
