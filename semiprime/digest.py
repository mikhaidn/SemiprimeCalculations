"""Canonical digests, so a result can be compared instead of trusted.

Two digests, both SHA-256 over a canonical text form:

``segment_digest``
    Covers one half-open range and its results only, never timings, engine
    names or chunk sizes. Rerun the same ``[lo, hi)`` with any implementation,
    any thread count, any chunk size, and the digest must match. This is the
    acceptance test for the C++ port against the Python reference.

``band_digest``
    Covers merged totals for a whole band, so it is also independent of the
    segment width a run happened to use.

The canonical form is line-oriented text with fixed field order, which is why
the digest does not depend on dictionary or merge order.
"""

from __future__ import annotations

import hashlib

SEGMENT_MAGIC = "semiprime-segment-v2"
BAND_MAGIC = "semiprime-band-v2"


def _lines_for_results(
    histogram: dict, members: dict, exceptions, deep, records=()
) -> list[str]:
    lines = []
    for delta in sorted(int(k) for k in histogram):
        count = histogram[delta] if delta in histogram else histogram[str(delta)]
        kept = members.get(delta, members.get(str(delta), []))
        lines.append(
            "delta %d %d %s" % (delta, count, ",".join(str(int(m)) for m in kept[:15]))
        )
    lines.extend("exception %d" % int(n) for n in sorted(int(x) for x in exceptions))
    lines.append("deep %d" % len(deep))
    lines.extend("deep-n %d" % int(n) for n in sorted(int(x) for x in deep))
    lines.extend("record %d %d" % (int(n), int(d)) for n, d in records)
    return lines


def segment_digest(
    lo: int, hi: int, histogram: dict, members: dict, exceptions, deep, records=()
) -> str:
    lines = [SEGMENT_MAGIC, "lo %d" % lo, "hi %d" % hi]
    lines += _lines_for_results(histogram, members, exceptions, deep, records)
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def band_digest(
    start: int, hi: int, histogram: dict, members: dict, exceptions, deep, records=()
) -> str:
    lines = [BAND_MAGIC, "start %d" % start, "hi %d" % hi]
    lines += _lines_for_results(histogram, members, exceptions, deep, records)
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def digest_of_scan(result) -> str:
    return segment_digest(
        result.lo,
        result.hi,
        result.histogram,
        result.members,
        result.exceptions,
        result.deep,
        result.records,
    )


def digest_of_totals(totals: dict, hi: int | None = None) -> str:
    return band_digest(
        totals["start"],
        totals["frontier"] if hi is None else hi,
        totals["histogram"],
        totals["members"],
        totals["exceptions"],
        totals["deep"],
        totals["records"],
    )
