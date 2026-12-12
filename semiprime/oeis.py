"""Output in the conventions of the two sequences this work feeds.

A241922
    "Smallest k^2 >= 0 such that n-k^2 is semiprime, or a(n)=2 if there is no
    such k^2." Offset 1. So a(n) is the square, not the root, and 2 is the
    sentinel for the n that have no k at all, which works because 2 is not a
    square. The published b-file runs to n = 1000.

A100570
    "Numbers that are not the sum of a square and a semiprime", keywords nonn,
    hard, more: 1, 2, 3, 12, 17, 28, 32, 72, 108, 117, 297, 657. The scan's
    exception list is the tail of this sequence; 1, 2 and 3 sit below the band
    start and are added here.

A047160
    "For n >= 2, a(n) = smallest number m >= 0 such that n-m and n+m are both
    primes, or -1 if no such m exists." This is the square-n case of A241922:
    for n = m^2 the minimal k is A047160(m), so the published terms are an
    independent check on the square record scan.
"""

from __future__ import annotations

import math

SENTINEL = 2  # a(n) for an n with no k at all; 2 is not a square
A100570_BELOW_BAND = [1, 2, 3]


def a241922(delta: int | None) -> int:
    """Translate a minimal delta into the sequence's own value."""
    if delta is None or delta < 0:
        return SENTINEL
    return delta * delta


def write_bfile(path: str, values: dict[int, int], lo: int, hi: int) -> int:
    """OEIS b-file format: one ``n a(n)`` pair per line, ascending."""
    written = 0
    with open(path, "w") as fh:
        for n in range(lo, hi):
            if n not in values:
                continue
            fh.write("%d %d\n" % (n, values[n]))
            written += 1
    return written


def is_square(n: int) -> bool:
    root = math.isqrt(n)
    return root * root == n


def split_records(records) -> tuple[list, list]:
    """Square records and non-square records, kept apart.

    For a square n the problem reduces to a Goldbach partition of 2*sqrt(n), so
    square records are reachable far beyond the exhaustive band and are found by
    a different scan. Non-square records are rare and only the exhaustive scan
    finds them, so mixing the two would bury them.
    """
    squares, others = [], []
    for n, delta in records:
        entry = {"n": int(n), "k": int(delta), "a_n": a241922(int(delta))}
        if is_square(int(n)):
            entry["m"] = math.isqrt(int(n))
            squares.append(entry)
        else:
            others.append(entry)
    return squares, others


def records_text(records, title: str) -> str:
    lines = [
        title,
        "n, k, k^2 (A241922 value), and m where n = m^2",
        "-" * 66,
    ]
    for n, delta in records:
        root = math.isqrt(int(n))
        square = " m=%d" % root if root * root == int(n) else ""
        lines.append("%d %d %d%s" % (int(n), int(delta), int(delta) ** 2, square))
    return "\n".join(lines) + "\n"


def a100570_terms(exceptions) -> list[int]:
    """The sequence's terms given a scan's exception list."""
    return A100570_BELOW_BAND + [n for n in sorted(int(x) for x in exceptions)]
