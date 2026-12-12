"""The current-state file.

One file, rewritten whenever a number changes, holding everything that moves:
how far the search has got, the record progression, the numbers that are not a
square plus a semiprime, and the digests that identify the computation.

The layout is fixed and one fact to a line, so a diff between two revisions
shows only what actually changed: a moved frontier is one line, a new record is
one added line.
"""

from __future__ import annotations

import datetime
import math

from . import digest, oeis, version

FILENAME = "CURRENT.md"


def _line(label: str, value) -> str:
    return "%-22s %s" % (label + ":", value)


def cross_check(band: dict, squares: dict) -> tuple[int, list[tuple[int, int, object]]]:
    """Square records of the exhaustive scan against the m scan.

    Returns how many agreed and a list of (n, exhaustive delta, m scan delta)
    for any that did not. A square record of the exhaustive scan beats every n
    below it, so it beats every square below it, so the m scan must hold the
    same pair.
    """
    by_m = {m: k for m, k in squares["records"]}
    agree = 0
    disagree: list[tuple[int, int, object]] = []
    for n, d in band["records"]:
        root = math.isqrt(n)
        if root * root != n or root >= squares["frontier_m"]:
            continue
        if by_m.get(root) == d:
            agree += 1
        else:
            disagree.append((n, d, by_m.get(root, "not a record")))
    return agree, disagree


def render(
    band: dict | None,
    squares: dict | None = None,
    *,
    code_version: str | None = None,
    now: str | None = None,
) -> str:
    """The whole file as text. `band` and `squares` are merged totals."""
    stamp = now or datetime.datetime.now(datetime.timezone.utc).strftime(
        "%Y-%m-%dT%H:%M:%SZ"
    )
    out = [
        "# Semiprime search: current state",
        "",
        "For each n this search finds the smallest delta >= 0 such that",
        "n - delta^2 is a semiprime. This file is written by the search itself;",
        "every number in it comes from a finished, checksummed segment.",
        "",
        _line("Updated", stamp),
        _line("Code version", code_version or version.code_version()),
        "",
    ]

    if band:
        largest = band["records"][-1] if band["records"] else None
        out += [
            "## Exhaustive search over every n",
            "",
            _line("Searched from", band["start"]),
            _line("Searched up to", band["frontier"]),
            _line("Segments finished", band["segments"]),
            _line("Delta buckets", len(band["histogram"])),
            _line("Semiprimes in range", band["histogram"].get(0, 0)),
            _line("Band digest", digest.digest_of_totals(band)),
        ]
        if largest:
            out += [
                _line("Largest delta", largest[1]),
                _line("  occurring at n", largest[0]),
                _line("  delta^2", largest[1] * largest[1]),
            ]
        if band["deep"]:
            out.append(
                _line("Beyond lookback", "%d (THE RUN IS INCOMPLETE)" % len(band["deep"]))
            )
        out += [
            "",
            "### Record progression",
            "",
            "Each line is an n whose delta is larger than every delta before it,",
            "as `n delta delta^2`. A new record adds one line.",
            "",
            "```",
        ]
        for n, d in band["records"]:
            out.append("%d %d %d" % (n, d, d * d))
        out += ["```", ""]

        terms = oeis.a100570_terms(band["exceptions"])
        out += [
            "### Not the sum of a square and a semiprime",
            "",
            "Every n in the searched range with no delta at all, with the three",
            "terms below the start of the range. This is A100570.",
            "",
            "```",
        ]
        for n in terms:
            out.append(str(n))
        out += ["```", ""]

    if squares:
        largest = squares["records"][-1] if squares["records"] else None
        out += [
            "## Squares only, scanned much further",
            "",
            "For n = m^2 the answer reduces to a Goldbach partition of 2m with the",
            "largest spread, so m can be scanned directly and n reaches m^2.",
            "",
            _line("Scanned m from", squares["start_m"]),
            _line("Scanned m up to", squares["frontier_m"]),
            _line("Equivalent n up to", squares["frontier_m"] ** 2),
            _line("Windows finished", squares.get("windows", "see the manifest")),
            _line("64-bit limit on n", "m = 4294967295; above that n = m^2 needs "
                                       "more than 64 bits"),
        ]
        if largest:
            m, k = largest
            out += [
                _line("Largest delta", k),
                _line("  occurring at m", m),
                _line("  that is n", m * m),
                _line("  delta^2", k * k),
            ]
        if squares["unresolved"]:
            out.append(
                _line("Unresolved m", "%d (SCAN WINDOW TOO SMALL)" % squares["unresolved"])
            )
        out += [
            "",
            "### Square record progression",
            "",
            "As `m n delta delta^2`, where n = m^2.",
            "",
            "```",
        ]
        for m, k in squares["records"]:
            out.append("%d %d %d %d" % (m, m * m, k, k * k))
        out += ["```", ""]

    if band and squares:
        agree, disagree = cross_check(band, squares)
        out += [
            "## The two scans against each other",
            "",
            "A record of the exhaustive scan that happens to be a square must also",
            "be a record of the m scan, with the same delta, since beating every n",
            "below it means beating every square below it. The two scans share no",
            "code and work in different directions, so this is a real check.",
            "",
            _line("Square records checked", agree + len(disagree)),
            _line("In agreement", agree),
            _line("Disagreeing", len(disagree) if disagree else 0),
        ]
        for n, mine, theirs in disagree:
            out.append("  DISAGREEMENT at n = %d: exhaustive %s, m scan %s" % (n, mine, theirs))
        out.append("")

    out += [
        "## What is exhaustive and what is sampled",
        "",
        "Read this before quoting any number above.",
        "",
        "- **Exhaustive.** Every n from the start of the range to the frontier was",
        "  tested against every delta from 0 upwards, so the delta buckets, the",
        "  record progression, the largest delta and the list of numbers that are",
        "  not a square plus a semiprime are complete over that range. Each",
        "  segment checks two invariants before it is accepted: its bucket counts",
        "  plus its exceptions account for every n in the segment, and its zero",
        "  bucket equals the number of semiprimes in the segment.",
        "- **Exhaustive, but squares only.** The m scan covers every m in its",
        "  range, so the square record progression is complete for square n up to",
        "  the frontier squared. It says nothing about non-square n in that range,",
        "  which this search has not reached.",
        "- **Sampled.** The independent verifier re-derives answers by factoring.",
        "  It checks every exception, every stored bucket member and every record",
        "  in full, and a random sample of ordinary n. A clean verifier run is",
        "  evidence, not a proof of the whole range.",
        "",
        "## How to check any of this",
        "",
        "    python3 -m semiprime status --dir <run directory>",
        "    python3 -m semiprime recheck --dir <run directory>      # recompute and compare digests",
        "    python3 tools/independent_verify.py --dir <run directory> --certify",
        "",
        "The verifier shares no code with the search: it factors the numbers",
        "itself and re-derives each answer.",
    ]
    return "\n".join(out) + "\n"
