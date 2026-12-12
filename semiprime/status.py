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
# Records below this n are too small to say anything about growth.
FIT_FROM_N = 1000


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


def growth_points(band: dict | None, squares: dict | None) -> list[tuple[int, int, bool]]:
    """Every record as (n, delta, is a square), smallest n first.

    The exhaustive records, then the square records beyond the exhaustive
    frontier, which are the only records known out there.
    """
    points = []
    frontier = 0
    if band:
        points += [(n, d, oeis.is_square(n)) for n, d in band["records"]]
        frontier = band["frontier"]
    if squares:
        points += [(m * m, k, True) for m, k in squares["records"] if m * m > frontier]
    return points


def growth_fit(points) -> tuple[float, float, int] | None:
    """Least-squares fit of delta = c * (ln n)^a over records with n >= FIT_FROM_N.

    Returns (c, a, how many records) or None when there are too few.
    """
    use = [(n, d) for n, d, _ in points if n >= FIT_FROM_N and d > 0]
    if len(use) < 3:
        return None
    xs = [math.log(math.log(n)) for n, _ in use]
    ys = [math.log(d) for _, d in use]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    a = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return math.exp(my - a * mx), a, len(use)


def _sci(n: int) -> str:
    """A large n as 4.72e9, a small one as itself."""
    return str(n) if n < 10**6 else "%.2fe%d" % (n / 10 ** int(math.log10(n)), int(math.log10(n)))


def findings(band: dict | None, squares: dict | None, plot_name: str | None = None) -> list[str]:
    """What the numbers below say, computed from them so it stays true.

    Each statement is recomputed on every rewrite: if a later segment breaks a
    pattern, the sentence changes with it rather than going stale.
    """
    out = ["## Findings so far", ""]
    if plot_name:
        out += ["![Record delta against n](%s)" % plot_name, ""]
    items = []

    if band and band["records"]:
        records = band["records"]
        flags = [oeis.is_square(n) for n, _ in records]
        if flags[-1]:
            tail = len(flags) - (flags[::-1].index(False) if False in flags else len(flags))
            first_n = records[tail][0]
            text = ("**Squares hold every record from n = %d on**: the last %d of %d "
                    "records up to n = %s are perfect squares." % (
                        first_n, len(flags) - tail, len(flags), _sci(band["frontier"])))
            if tail > 0:
                n, d = records[tail - 1]
                text += " The last record that is not a square is n = %d (delta %d)." % (n, d)
        else:
            n, d = records[-1]
            text = ("**The current record, n = %d (delta %d), is not a square**; %d of %d "
                    "records are squares." % (n, d, sum(flags), len(flags)))
        text += (" Why squares: n - k^2 = (m-k)(m+k) is already factored, so it is a "
                 "semiprime only when m-k and m+k are both prime, which is far rarer "
                 "than an arbitrary number being a semiprime.")
        items.append(text)

        terms = oeis.a100570_terms(band["exceptions"])
        items.append(
            "**No new numbers without a delta.** Only %d n are not a square plus a "
            "semiprime, the largest being %d; nothing from there to n = %s joins them "
            "(A100570, checked exhaustively)." % (len(terms), max(terms), _sci(band["frontier"]))
        )

    if squares and squares["records"]:
        srecs = squares["records"]
        coprime = sum(1 for m, _ in srecs if m % 3)
        items.append(
            "**Square records avoid m divisible by 3**: %d of %d have 3 not dividing m. "
            "Why: if 3 divides neither m nor k, it divides m^2 - k^2, so one factor "
            "must be 3 itself. For such m only every third delta can work, so they "
            "wait longest for a hit, which is also why every record delta past the "
            "first few is a multiple of 3." % (coprime, len(srecs))
        )

    fit = growth_fit(growth_points(band, squares))
    if fit:
        c, a, count = fit
        items.append(
            "**Record deltas grow like about (ln n)^%.1f** (delta = %.3g * (ln n)^%.2f, "
            "least squares on log delta against log ln n over the %d records from "
            "n = %d up). A Cramer-style heuristic for squares gives about (ln n)^3: "
            "each delta succeeds with probability near 1/(ln n)^2, and the longest "
            "losing run among about sqrt(n) tries adds one more ln n. This is a "
            "description of the data, not a proof." % (a, c, a, count, FIT_FROM_N)
        )

    if not items:
        return []
    for i, text in enumerate(items, 1):
        out.append("%d. %s" % (i, text))
    out.append("")
    return out


_SVG_STYLE = """
  .surface { fill: #ffffff; } .ink { fill: #191919; } .muted { fill: #666666; }
  .grid { stroke: #e7e7e7; } .axis { stroke: #c2c2c2; }
  .sq { fill: #257de0; stroke: #ffffff; } .nsq { fill: #ffffff; stroke: #f47230; }
  .fit { stroke: #666666; } .band { fill: #f4f4f4; }
  @media (prefers-color-scheme: dark) {
    .surface { fill: #191919; } .ink { fill: #efefef; } .muted { fill: #9c9c9c; }
    .grid { stroke: #303030; } .axis { stroke: #474747; }
    .sq { fill: #338ced; stroke: #191919; } .nsq { fill: #191919; stroke: #e76624; }
    .fit { stroke: #9c9c9c; } .band { fill: #222222; }
  }
  text { font: 12px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }
  .title { font-size: 15px; font-weight: 600; }
"""


def records_svg(band: dict | None, squares: dict | None) -> str | None:
    """A plot of every record delta against n, log scale in n, as an SVG.

    Filled dots are squares, hollow dots are not; the shaded part is where
    only squares have been searched. No timestamp, so the file changes only
    when a record or a frontier does.
    """
    points = [p for p in growth_points(band, squares) if p[0] >= FIT_FROM_N]
    if len(points) < 2:
        return None
    width, height = 760, 420
    left, right, top, bottom = 64, 24, 70, 52
    pw, ph = width - left - right, height - top - bottom
    x_lo = int(math.log10(FIT_FROM_N))
    x_hi = math.ceil(math.log10(points[-1][0]))
    y_max = max(d for _, d, _ in points)
    # A round tick step, 1, 2 or 5 times a power of ten, giving 4 to 8 ticks.
    y_step = next(f * 10 ** e for e in range(12) for f in (1, 2, 5) if y_max / (f * 10 ** e) <= 7)
    y_hi = math.ceil(y_max / y_step) * y_step

    def sx(n: float) -> float:
        return left + (math.log10(n) - x_lo) / (x_hi - x_lo) * pw

    def sy(d: float) -> float:
        return top + ph - d / y_hi * ph

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d"'
        ' role="img" aria-labelledby="t d">' % (width, height, width, height),
        "<style>%s</style>" % _SVG_STYLE,
        '<title id="t">Record delta against n</title>',
        '<desc id="d">Each record n with its smallest delta such that n - delta^2 is a '
        "semiprime, on a log scale in n. Filled dots are perfect squares.</desc>",
        '<rect class="surface" width="%d" height="%d"/>' % (width, height),
        '<text class="ink title" x="%d" y="24">Record delta against n</text>' % left,
        '<text class="muted" x="%d" y="42">Each dot beats every delta below it. '
        "Generated by the search; do not edit.</text>" % left,
    ]
    frontier = band["frontier"] if band else None
    if frontier and squares and sx(frontier) < left + pw:
        fx = sx(frontier)
        out.append('<rect class="band" x="%.1f" y="%d" width="%.1f" height="%d"/>'
                   % (fx, top, left + pw - fx, ph))
        out.append('<text class="muted" x="%.1f" y="%d">only squares searched past n = %s</text>'
                   % (fx + 6, top + 14, _sci(frontier)))
    for d in range(0, y_hi + 1, y_step):
        y = sy(d)
        out.append('<line class="grid" x1="%d" x2="%d" y1="%.1f" y2="%.1f"/>'
                   % (left, left + pw, y, y))
        out.append('<text class="muted" x="%d" y="%.1f" text-anchor="end">%d</text>'
                   % (left - 8, y + 4, d))
    for e in range(x_lo, x_hi + 1):
        x = sx(10 ** e)
        out.append('<line class="axis" x1="%.1f" x2="%.1f" y1="%d" y2="%d"/>'
                   % (x, x, top + ph, top + ph + 5))
        if (e - x_lo) % 2 == 0 or x_hi - x_lo <= 8:
            out.append('<text class="muted" x="%.1f" y="%d" text-anchor="middle">1e%d</text>'
                       % (x, top + ph + 20, e))
    out.append('<line class="axis" x1="%d" x2="%d" y1="%d" y2="%d"/>'
               % (left, left + pw, top + ph, top + ph))
    out.append('<text class="muted" x="%.1f" y="%d" text-anchor="middle">n (log scale)</text>'
               % (left + pw / 2, height - 10))
    out.append('<text class="muted" transform="translate(16 %.1f) rotate(-90)" '
               'text-anchor="middle">record delta</text>' % (top + ph / 2))

    fit = growth_fit(points)
    if fit:
        c, a, _ = fit
        steps = 60
        path = []
        for i in range(steps + 1):
            n = 10 ** (x_lo + (x_hi - x_lo) * i / steps)
            path.append("%s%.1f %.1f" % ("M" if i == 0 else "L", sx(n),
                                         sy(min(c * math.log(n) ** a, y_hi))))
        out.append('<path class="fit" d="%s" fill="none" stroke-width="1.5" '
                   'stroke-dasharray="5 4"/>' % " ".join(path))

    for n, d, square in points:
        out.append('<circle class="%s" cx="%.1f" cy="%.1f" r="4.5" stroke-width="2">'
                   '<title>n = %d, delta = %d%s</title></circle>'
                   % ("sq" if square else "nsq", sx(n), sy(d), n, d,
                      " (= %d^2)" % math.isqrt(n) if square else ""))
    n, d, _ = points[-1]
    out.append('<text class="ink" x="%.1f" y="%.1f" text-anchor="end">delta %d</text>'
               % (sx(n) - 9, sy(d) + 4, d))

    lx, ly = left + 8, 58
    out.append('<circle class="sq" cx="%d" cy="%d" r="4.5" stroke-width="2"/>' % (lx, ly))
    out.append('<text class="muted" x="%d" y="%d">n is a square</text>' % (lx + 10, ly + 4))
    out.append('<circle class="nsq" cx="%d" cy="%d" r="4.5" stroke-width="2"/>' % (lx + 120, ly))
    out.append('<text class="muted" x="%d" y="%d">not a square</text>' % (lx + 130, ly + 4))
    if fit:
        out.append('<line class="fit" x1="%d" x2="%d" y1="%d" y2="%d" stroke-width="1.5" '
                   'stroke-dasharray="5 4"/>' % (lx + 236, lx + 256, ly, ly))
        out.append('<text class="muted" x="%d" y="%d">fit: %.3g (ln n)^%.2f</text>'
                   % (lx + 262, ly + 4, fit[0], fit[1]))
    out.append("</svg>")
    return "\n".join(out) + "\n"


def render(
    band: dict | None,
    squares: dict | None = None,
    *,
    code_version: str | None = None,
    now: str | None = None,
    plot_name: str | None = None,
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
    out += findings(band, squares, plot_name)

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
