"""Packed bitset helpers.

One bit per integer, LSB-first inside each byte: the bit for value ``v`` in a
bitset covering ``[lo, hi)`` lives at byte ``(v - lo) >> 3``, bit ``(v - lo) & 7``.
A band of 2**32 integers is 512 MB of bits, against the ~70 bytes per integer
that two Python int lists cost.
"""

from __future__ import annotations

import numpy as np


def nbytes_for(count: int) -> int:
    return (count + 7) // 8


def empty(count: int) -> np.ndarray:
    """A zeroed packed bitset able to hold ``count`` bits."""
    return np.zeros(nbytes_for(count), dtype=np.uint8)


def set_from_bool(target: np.ndarray, offset: int, flags: np.ndarray) -> None:
    """Write ``flags`` (bool array) into ``target`` starting at bit ``offset``.

    ``offset`` must be a multiple of 8 so that whole bytes are replaced and
    neighbouring sub-windows never touch the same byte.
    """
    if offset % 8:
        raise ValueError("offset must be byte aligned, got %d" % offset)
    packed = np.packbits(flags, bitorder="little")
    start = offset // 8
    target[start : start + packed.size] = packed


def get(bitset: np.ndarray, lo: int, values: np.ndarray) -> np.ndarray:
    """Look up ``values`` (absolute integers) in a bitset covering ``[lo, ...)``."""
    idx = values - lo
    byte = bitset[idx >> 3]
    return ((byte >> (idx & 7).astype(np.uint8)) & np.uint8(1)).astype(bool)


def popcount(bitset: np.ndarray) -> int:
    return int(np.unpackbits(bitset).sum())


def count_range(bitset: np.ndarray, lo: int, a: int, b: int, chunk: int = 1 << 23) -> int:
    """How many bits are set for values in ``[a, b)``, counted without unpacking
    the whole bitset at once."""
    total = 0
    for c0 in range(a, b, chunk):
        c1 = min(c0 + chunk, b)
        first, last = c0 - lo, c1 - lo
        byte_lo, byte_hi = first >> 3, (last + 7) >> 3
        unpacked = np.unpackbits(bitset[byte_lo:byte_hi], bitorder="little")
        total += int(unpacked[first - (byte_lo << 3) : last - (byte_lo << 3)].sum())
    return total
