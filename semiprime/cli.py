"""Command line driver.

    python3 -m semiprime run     --dir runs/band --to 2**32 --workers 4 --budget 420
    python3 -m semiprime squares --dir runs/squares --to-m 10**9 --workers 4 --budget 420
    python3 -m semiprime status  --dir runs/band
    python3 -m semiprime merge   --dir runs/band --summary summary.txt
    python3 -m semiprime verify  --dir runs/band --reference reference/2-28.json
    python3 -m semiprime records --dir runs/band --squares-dir runs/squares --out-dir results-incremental
    python3 -m semiprime recheck --dir runs/band
    python3 -m semiprime bfile   --lo 1 --hi 100001 --out b241922.txt
    python3 -m semiprime segment --lo 5 --hi 67108864 --out seg.json
    python3 -m semiprime compare --lo 5 --hi 2**24 --bin cpp/build/semiprime_segment
    python3 -m semiprime query   --n 106956964
    python3 -m semiprime published --upto 8

``run`` and ``squares`` are resumable and interruptible. Each segment is
computed by one worker into its own file and only then folded into the
manifest, so a run that is cut off mid-segment loses that segment's work and
records nothing. There is no partial state.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time

from . import digest, engine, manifest, oeis, squares, status, version

REPO_ROOT = version.REPO_ROOT


def _int(expr: str) -> int:
    """Accept 2**32, 1<<30, 1_000_000_000 and 10**9."""
    return int(eval(expr, {"__builtins__": {}}, {}))  # noqa: S307 - local arithmetic only


# --------------------------------------------------------------- scheduling


class Fanout:
    """Runs whole segments in parallel subprocesses inside a time budget.

    Only whole segments are checkpointed. When the budget runs out, running
    workers are left to finish if they are close, and nothing half-done is
    recorded.
    """

    def __init__(self, workers: int, budget: float | None, verbose: bool = True):
        self.workers = max(1, workers)
        self.budget = budget
        self.started = time.perf_counter()
        self.verbose = verbose
        self.durations: list[float] = []

    @property
    def elapsed(self) -> float:
        return time.perf_counter() - self.started

    def room_for_another(self) -> bool:
        if self.budget is None:
            return True
        if not self.durations:
            return self.elapsed < self.budget
        typical = sum(self.durations) / len(self.durations)
        return self.elapsed + typical <= self.budget

    def run(self, jobs, on_done) -> int:
        """``jobs`` yields (key, argv). ``on_done`` is called per finished job."""
        running: dict = {}
        finished = 0
        pending = iter(jobs)
        exhausted = False
        while True:
            while not exhausted and len(running) < self.workers and self.room_for_another():
                try:
                    key, argv = next(pending)
                except StopIteration:
                    exhausted = True
                    break
                running[key] = (subprocess.Popen(argv), time.perf_counter(), argv)
            if not running:
                break
            time.sleep(0.05)
            for key in list(running):
                proc, began, argv = running[key]
                code = proc.poll()
                if code is None:
                    continue
                del running[key]
                took = time.perf_counter() - began
                if code != 0:
                    print("worker for %s failed with exit code %d: %s"
                          % (key, code, " ".join(argv)))
                    continue
                self.durations.append(took)
                on_done(key, took)
                finished += 1
            if exhausted and not running:
                break
            if not exhausted and not self.room_for_another() and not running:
                break
        return finished


def _segment_argv(args, lo: int, hi: int, lookback: int, out: str) -> list[str]:
    if args.engine == "cpp":
        return [
            args.bin,
            "--lo", str(lo), "--hi", str(hi),
            "--lookback", str(lookback),
            "--threads", str(args.threads),
            "--out", out,
        ]
    return [
        sys.executable, "-m", "semiprime", "segment",
        "--lo", str(lo), "--hi", str(hi),
        "--lookback", str(lookback),
        "--out", out,
    ]


def _squares_argv(args, lo: int, hi: int, out: str) -> list[str]:
    if args.engine == "cpp":
        return [
            args.bin,
            "--lo-m", str(lo), "--hi-m", str(hi),
            "--max-k", str(args.max_k),
            "--threads", str(args.threads),
            "--out", out,
        ]
    return [
        sys.executable, "-m", "semiprime", "square-window",
        "--lo-m", str(lo), "--hi-m", str(hi),
        "--max-k", str(args.max_k),
        "--out", out,
    ]


def _check_code_version(run: manifest.Run, args) -> None:
    """A run whose code changed re-verifies a finished segment before appending."""
    if run.code_matches() or not run.data["segments"]:
        if not run.code_matches():
            run.accept_code_version()
        return
    index = run.data["segments"][0]["index"]
    print(
        "the code version changed (manifest %s, this build %s); rechecking segment %d "
        "before appending" % (run.data.get("code_version"), version.code_version(), index)
    )
    if not _recheck_segment(run, index, args):
        raise SystemExit(
            "segment %d does not reproduce with this build, so this run will not append. "
            "Point --dir at a new directory, or restore the code version the manifest "
            "records." % index
        )
    run.accept_code_version()
    print("segment %d reproduced exactly; recording the new code version" % index)


def _recheck_segment(run: manifest.Run, index: int, args) -> bool:
    lo, hi = run.segment_bounds(index)
    with open(run.segment_path(index)) as fh:
        stored = json.load(fh)
    out = os.path.join("/tmp", "semiprime-recheck-%d.json" % index)
    if run.kind == "squares":
        argv = _squares_argv(args, lo, hi, out)
    else:
        argv = _segment_argv(args, lo, hi, run.lookback, out)
    subprocess.run(argv, check=True)
    with open(out) as fh:
        fresh = json.load(fh)
    os.unlink(out)
    return fresh["digest"] == stored["digest"]


# ------------------------------------------------------------------ commands


def _open_run(directory: str) -> manifest.Run:
    """Open a run that already exists, taking its parameters from the manifest."""
    with open(os.path.join(directory, manifest.MANIFEST_NAME)) as fh:
        kind = json.load(fh).get("kind", "band")
    return manifest.Run.open(directory, start=None, segment_width=None, lookback=None,
                             kind=kind)


def _has_run(directory: str | None) -> bool:
    return bool(directory) and os.path.exists(
        os.path.join(directory, manifest.MANIFEST_NAME)
    )


def _load_totals(band_dir: str | None, squares_dir: str | None, check: bool):
    band = squares_totals = None
    code = None
    if _has_run(band_dir):
        run = _open_run(band_dir)
        band = run.merge(check=check)
        code = run.data.get("code_version")
    if _has_run(squares_dir):
        srun = _open_run(squares_dir)
        squares_totals = manifest.merge_squares(srun, check=check)
        code = code or srun.data.get("code_version")
    return band, squares_totals, code


def plot_path(path: str) -> str:
    """The plot that goes with a current-state file: CURRENT.md -> CURRENT-records.svg."""
    return os.path.splitext(path)[0] + "-records.svg"


def current_text(band_dir: str | None, squares_dir: str | None, check: bool = False,
                 plot_name: str | None = None) -> str:
    """The text of the current-state file for one or both kinds of run."""
    band, squares_totals, code = _load_totals(band_dir, squares_dir, check)
    return status.render(band, squares_totals, code_version=code, plot_name=plot_name)


def _write_atomic(path: str, text: str) -> None:
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write(text)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def _read(path: str) -> str:
    if os.path.exists(path):
        with open(path) as fh:
            return fh.read()
    return ""


def write_current(path: str, band_dir: str | None, squares_dir: str | None,
                  check: bool = False) -> bool:
    """Rewrite the current-state file and its plot; True when either changed.

    Only the timestamp line differs when nothing has moved, so that line is
    ignored when deciding whether anything changed. The caller can then commit
    only on a real change. The plot has no timestamp.
    """
    band, squares_totals, code = _load_totals(band_dir, squares_dir, check)
    svg_path = plot_path(path)
    svg = status.records_svg(band, squares_totals)
    text = status.render(band, squares_totals, code_version=code,
                         plot_name=os.path.basename(svg_path) if svg else None)

    def without_stamp(body: str) -> str:
        return "\n".join(
            line for line in body.splitlines() if not line.startswith("Updated:")
        )

    old = _read(path)
    changed = without_stamp(old) != without_stamp(text)
    if changed or not old:
        _write_atomic(path, text)
    if svg and _read(svg_path) != svg:
        _write_atomic(svg_path, svg)
        changed = True
    return changed


_LAST_CURRENT = [0.0]
CURRENT_MIN_INTERVAL = 20.0


def maybe_write_current(path: str | None, band_dir, squares_dir, force: bool = False) -> None:
    """Rewrite the current-state file, but not more often than every 20s.

    Rewriting it means re-reading every finished segment, so on a long run the
    cost grows with the number of segments. The manifest is the record of what
    is finished either way; this file is a view of it, and the end of a run
    always writes it.
    """
    if not path:
        return
    now = time.perf_counter()
    if not force and now - _LAST_CURRENT[0] < CURRENT_MIN_INTERVAL:
        return
    _LAST_CURRENT[0] = now
    write_current(path, band_dir, squares_dir)


def cmd_current(args) -> int:
    changed = write_current(args.out, args.dir, args.squares_dir, check=not args.no_check)
    print("%s %s" % ("wrote" if changed else "unchanged", args.out))
    return 0


def cmd_segment(args) -> int:
    """One segment, no manifest. This is what a worker runs."""
    payload = engine.run_segment(
        args.lo, args.hi, args.lookback, sub_window=args.sub_window, chunk=args.chunk
    )
    manifest.write_json_atomic(args.out, payload)
    return 0


def cmd_square_window(args) -> int:
    payload = squares.scan_m_range(args.lo_m, args.hi_m, max_k=args.max_k)
    manifest.write_json_atomic(args.out, payload)
    return 0


def cmd_run(args) -> int:
    run = manifest.Run.open(
        args.dir, start=args.start, segment_width=args.width, lookback=args.lookback
    )
    _check_code_version(run, args)
    limit = args.to

    def jobs():
        index = run.next_index()
        while True:
            lo, hi = run.segment_bounds(index)
            if hi > limit:
                return
            if index in run.done_indices:
                index += 1
                continue
            yield index, _segment_argv(args, lo, hi, run.lookback, run.segment_path(index))
            index += 1

    fan = Fanout(args.workers, args.budget)

    def done(index, took):
        run.record(index, args.engine)
        lo, hi = run.segment_bounds(index)
        with open(run.segment_path(index)) as fh:
            payload = json.load(fh)
        print(
            "segment %d  [%d, %d)  %.1fs  %.2f M n/s  max delta %s  %d records  digest %s"
            % (index, lo, hi, took, (hi - lo) / took / 1e6, payload["max_delta"],
               len(payload.get("records", [])), payload["digest"][:16])
        )
        if payload["deep"]:
            print("  %d numbers exceeded the lookback window of %d"
                  % (len(payload["deep"]), run.lookback))
        maybe_write_current(args.current, args.dir, args.squares_dir)

    count = fan.run(jobs(), done)
    print("%d segments finished in %.1fs; frontier is now %d" % (count, fan.elapsed, run.frontier))
    if args.current:
        maybe_write_current(args.current, args.dir, args.squares_dir, force=True)
        print("current state written to %s" % args.current)
    return 0


def cmd_squares(args) -> int:
    run = manifest.Run.open(
        args.dir, start=args.start_m, segment_width=args.width, lookback=0, kind="squares"
    )
    _check_code_version(run, args)
    limit = args.to_m

    def jobs():
        index = run.next_index()
        while True:
            lo, hi = run.segment_bounds(index)
            if hi > limit:
                return
            if index in run.done_indices:
                index += 1
                continue
            yield index, _squares_argv(args, lo, hi, run.segment_path(index))
            index += 1

    fan = Fanout(args.workers, args.budget)

    def done(index, took):
        run.record(index, args.engine)
        lo, hi = run.segment_bounds(index)
        with open(run.segment_path(index)) as fh:
            payload = json.load(fh)
        biggest = payload["records"][-1][1] if payload["records"] else None
        print(
            "m window %d  [%d, %d)  %.1fs  %.2f M m/s  largest k %s  digest %s"
            % (index, lo, hi, took, (hi - lo) / took / 1e6, biggest, payload["digest"][:16])
        )
        if payload.get("unresolved"):
            print("  WARNING: %d values of m found no k up to %d"
                  % (payload["unresolved"], args.max_k))
        maybe_write_current(args.current, args.band_dir, args.dir)

    count = fan.run(jobs(), done)
    print("%d windows finished in %.1fs; m frontier is now %d"
          % (count, fan.elapsed, run.frontier))
    if args.current:
        maybe_write_current(args.current, args.band_dir, args.dir, force=True)
        print("current state written to %s" % args.current)
    return 0


def cmd_status(args) -> int:
    run = manifest.Run.open(args.dir, start=None, segment_width=None, lookback=None,
                            kind=json.load(open(os.path.join(args.dir, "manifest.json")))
                            .get("kind", "band"))
    segs = run.data["segments"]
    print("directory       %s" % args.dir)
    print("kind            %s" % run.kind)
    print("code version    %s (this build %s)"
          % (run.data.get("code_version"), version.code_version()))
    print("start           %d" % run.start)
    print("segment width   %d" % run.segment_width)
    if run.kind == "band":
        print("lookback        %d (delta up to %d)"
              % (run.lookback, math.isqrt(run.lookback)))
    print("segments done   %d" % len(segs))
    print("frontier        %d" % run.frontier)
    if segs:
        seconds = sum(s.get("seconds") or 0 for s in segs)
        covered = sum(s["hi"] - s["lo"] for s in segs)
        print("covered         %d in %.1fs" % (covered, seconds))
        if seconds:
            print("throughput      %.2f M/s of engine time" % (covered / seconds / 1e6))
        if run.kind == "band":
            print("max delta       %d" % max(s.get("max_delta", -1) for s in segs))
            deep = sum(s.get("deep", 0) for s in segs)
            if deep:
                print("needs deeper    %d numbers exceeded the lookback" % deep)
        gaps = sorted(set(range(run.start // run.segment_width,
                                max(run.done_indices) + 1)) - run.done_indices)
        if gaps:
            print("gaps            %s" % gaps[:10])
    return 0


def cmd_merge(args) -> int:
    run = manifest.Run.open(args.dir, start=None, segment_width=None, lookback=None)
    totals = run.merge(check=not args.no_checksum)
    print("merged %d segments, [%d .. %d)"
          % (totals["segments"], totals["start"], totals["frontier"]))
    print("band digest %s" % digest.digest_of_totals(totals))
    print("buckets %d, max delta %d, exceptions %d, records %d"
          % (len(totals["histogram"]), max(totals["histogram"]),
             len(totals["exceptions"]), len(totals["records"])))
    print("exceptions %s" % totals["exceptions"])
    if args.summary:
        with open(args.summary, "w") as fh:
            fh.write(manifest.summary_text(totals))
        print("summary written to %s" % args.summary)
    if args.json:
        manifest.write_json_atomic(args.json, {
            "start": totals["start"],
            "hi": totals["frontier"],
            "band_digest": digest.digest_of_totals(totals),
            "histogram": {str(k): v for k, v in sorted(totals["histogram"].items())},
            "members": {str(k): v for k, v in sorted(totals["members"].items())},
            "exceptions": totals["exceptions"],
            "deep": totals["deep"],
            "records": [[n, d] for n, d in totals["records"]],
        })
        print("totals written to %s" % args.json)
    return 0


def cmd_verify(args) -> int:
    run = manifest.Run.open(args.dir, start=None, segment_width=None, lookback=None)
    totals = run.merge(check=True)
    with open(args.reference) as fh:
        reference = json.load(fh)
    problems = manifest.compare_to_reference(totals, reference)
    if problems:
        print("MISMATCH against %s" % args.reference)
        for line in problems[:40]:
            print("  " + line)
        return 1
    print("matches %s exactly: %d buckets, max delta %d, exceptions %s"
          % (args.reference, len(totals["histogram"]), max(totals["histogram"]),
             totals["exceptions"]))
    print("band digest %s" % digest.digest_of_totals(totals))
    return 0


def cmd_records(args) -> int:
    os.makedirs(args.out_dir, exist_ok=True)
    band_records: list[tuple[int, int]] = []
    if args.dir:
        run = manifest.Run.open(args.dir, start=None, segment_width=None, lookback=None)
        totals = run.merge(check=not args.no_checksum)
        band_records = [(int(n), int(d)) for n, d in totals["records"]]
        squares_in_band, others = oeis.split_records(band_records)
        path = os.path.join(args.out_dir, "records-nonsquare.txt")
        with open(path, "w") as fh:
            fh.write(oeis.records_text(
                [(r["n"], r["k"]) for r in others],
                "Non-square records in [%d .. %d), from the exhaustive scan"
                % (totals["start"], totals["frontier"]),
            ))
        print("%d non-square records -> %s" % (len(others), path))
        print("  (%d of the %d records in this band are squares, which the square scan "
              "covers much further)" % (len(squares_in_band), len(band_records)))
        a100570 = oeis.a100570_terms(totals["exceptions"])
        path = os.path.join(args.out_dir, "a100570-terms.txt")
        with open(path, "w") as fh:
            fh.write("A100570, numbers that are not the sum of a square and a semiprime\n")
            fh.write("searched exhaustively over [%d .. %d)\n" % (totals["start"], totals["frontier"]))
            fh.write("%s\n" % ", ".join(str(n) for n in a100570))
        print("A100570 terms -> %s: %s" % (path, a100570))

    if args.squares_dir:
        srun = manifest.Run.open(args.squares_dir, start=None, segment_width=None,
                                 lookback=None, kind="squares")
        stotals = manifest.merge_squares(srun, check=not args.no_checksum)
        recs = [(m * m, k) for m, k in stotals["records"]]
        path = os.path.join(args.out_dir, "records-square.txt")
        with open(path, "w") as fh:
            fh.write(oeis.records_text(
                recs,
                "Square records n = m^2 for m in [%d .. %d), where k = A047160(m)"
                % (stotals["start_m"], stotals["frontier_m"]),
            ))
        print("%d square records over m < %d -> %s"
              % (len(recs), stotals["frontier_m"], path))
        if recs:
            n, k = recs[-1]
            print("  largest: n = %d = %d^2, k = %d, k^2 = %d"
                  % (n, math.isqrt(n), k, k * k))
        if stotals["unresolved"]:
            print("  WARNING: %d values of m found no k" % stotals["unresolved"])
    return 0


def cmd_recheck(args) -> int:
    run = manifest.Run.open(args.dir, start=None, segment_width=None, lookback=None,
                            kind=json.load(open(os.path.join(args.dir, "manifest.json")))
                            .get("kind", "band"))
    indices = [args.index] if args.index is not None else [s["index"] for s in run.data["segments"]][: args.count]
    bad = []
    for index in indices:
        ok = _recheck_segment(run, index, args)
        print("segment %d %s" % (index, "reproduces exactly" if ok else "DOES NOT REPRODUCE"))
        if not ok:
            bad.append(index)
    if bad:
        return 1
    print("%d segment(s) rechecked with code version %s" % (len(indices), version.code_version()))
    return 0


def cmd_bfile(args) -> int:
    from . import scan, sieve

    lookback = min(args.lookback, max(args.hi, 8))
    bits_lo = 0
    bitset = sieve.sieve_band(bits_lo, max(args.hi, 8))
    deltas = scan.delta_array(bitset, bits_lo, max(args.lo, 1), args.hi, lookback)
    values = {
        n: oeis.a241922(int(deltas[n - max(args.lo, 1)]))
        for n in range(max(args.lo, 1), args.hi)
    }
    written = oeis.write_bfile(args.out, values, max(args.lo, 1), args.hi)
    biggest = max(values, key=lambda n: values[n])
    print("A241922 b-file: %d lines -> %s" % (written, args.out))
    print("largest value in range: a(%d) = %d" % (biggest, values[biggest]))
    return 0


def cmd_compare(args) -> int:
    mine = engine.run_segment(args.lo, args.hi, args.lookback)
    out = args.out or "/tmp/semiprime-compare-cpp.json"
    subprocess.run([args.bin, "--lo", str(args.lo), "--hi", str(args.hi),
                    "--lookback", str(args.lookback), "--threads", str(args.threads),
                    "--out", out], check=True)
    with open(out) as fh:
        theirs = json.load(fh)
    print("python %s  %.1fs" % (mine["digest"], mine["seconds"]))
    print("cpp    %s  %.1fs" % (theirs["digest"], theirs["seconds"]))
    if mine["digest"] != theirs["digest"]:
        print("DIGESTS DIFFER for [%d, %d)" % (args.lo, args.hi))
        for key in ("max_delta", "semiprimes"):
            if mine.get(key) != theirs.get(key):
                print("  %s: python %s, cpp %s" % (key, mine.get(key), theirs.get(key)))
        for delta in sorted(set(mine["histogram"]) | set(theirs["histogram"]), key=int):
            a, b = mine["histogram"].get(delta), theirs["histogram"].get(delta)
            if a != b:
                print("  delta %s: python %s, cpp %s" % (delta, a, b))
        if mine.get("records") != theirs.get("records"):
            print("  records differ: python %d, cpp %d"
                  % (len(mine.get("records", [])), len(theirs.get("records", []))))
        return 1
    print("identical, and %.1fx faster" % (mine["seconds"] / max(theirs["seconds"], 1e-9)))
    return 0


def cmd_query(args) -> int:
    print(json.dumps(engine.delta_for(args.n, lookback=args.lookback)))
    return 0


def cmd_published(args) -> int:
    with open(args.table) as fh:
        table = json.load(fh)
    ok = True
    for power in range(2, args.upto + 1):
        expected = table["counts"].get(str(power))
        if expected is None:
            continue
        started = time.perf_counter()
        mine = engine.band_semiprime_count(10**power)
        elapsed = time.perf_counter() - started
        ok = ok and mine == expected
        print("semiprimes below 10^%d: this sieve %d, %s %d -> %s (%.1fs)"
              % (power, mine, table["source_id"], expected,
                 "agrees" if mine == expected else "DISAGREES", elapsed))
    print("source: %s" % table["source_url"])
    return 0 if ok else 1


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="semiprime")
    sub = parser.add_subparsers(dest="command", required=True)

    def add_engine(p, default_bin="cpp/build/semiprime_segment"):
        p.add_argument("--engine", choices=("python", "cpp"), default="cpp")
        p.add_argument("--bin", default=os.path.join(REPO_ROOT, default_bin))
        p.add_argument("--threads", type=int, default=1,
                       help="threads inside one segment; workers run segments in parallel")

    p = sub.add_parser("run", help="extend a band, resuming from the manifest")
    p.add_argument("--dir", required=True)
    p.add_argument("--to", type=_int, required=True)
    p.add_argument("--start", type=_int, default=5)
    p.add_argument("--width", type=_int, default=1 << 26)
    p.add_argument("--lookback", type=_int, default=4_000_000)
    p.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    p.add_argument("--budget", type=float, default=None,
                   help="seconds; stop starting segments that would not finish in time")
    p.add_argument("--current", default=None,
                   help="rewrite this current-state file after each finished segment")
    p.add_argument("--squares-dir", dest="squares_dir", default=None,
                   help="a squares run to include in the current-state file")
    add_engine(p)
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("squares", help="extend the square record scan over m")
    p.add_argument("--dir", required=True)
    p.add_argument("--to-m", dest="to_m", type=_int, required=True)
    p.add_argument("--start-m", dest="start_m", type=_int, default=2)
    p.add_argument("--width", type=_int, default=1 << 24)
    p.add_argument("--max-k", dest="max_k", type=_int, default=squares.DEFAULT_MAX_K)
    p.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    p.add_argument("--budget", type=float, default=None)
    p.add_argument("--current", default=None,
                   help="rewrite this current-state file after each finished window")
    p.add_argument("--band-dir", dest="band_dir", default=None,
                   help="an exhaustive run to include in the current-state file")
    add_engine(p, "cpp/build/square_records")
    p.set_defaults(func=cmd_squares)

    p = sub.add_parser("current", help="write the current-state file")
    p.add_argument("--dir", default=None, help="an exhaustive run directory")
    p.add_argument("--squares-dir", dest="squares_dir", default=None)
    p.add_argument("--out", required=True)
    p.add_argument("--no-check", action="store_true",
                   help="skip the per-segment checksums (faster, less certain)")
    p.set_defaults(func=cmd_current)

    p = sub.add_parser("segment", help="compute one segment into a file (used by workers)")
    p.add_argument("--lo", type=_int, required=True)
    p.add_argument("--hi", type=_int, required=True)
    p.add_argument("--lookback", type=_int, default=4_000_000)
    p.add_argument("--sub-window", dest="sub_window", type=_int, default=1 << 23)
    p.add_argument("--chunk", type=_int, default=1 << 20)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_segment)

    p = sub.add_parser("square-window", help="compute one m window into a file")
    p.add_argument("--lo-m", dest="lo_m", type=_int, required=True)
    p.add_argument("--hi-m", dest="hi_m", type=_int, required=True)
    p.add_argument("--max-k", dest="max_k", type=_int, default=squares.DEFAULT_MAX_K)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_square_window)

    p = sub.add_parser("status", help="where a run stands")
    p.add_argument("--dir", required=True)
    p.set_defaults(func=cmd_status)

    p = sub.add_parser("merge", help="add up the finished segments")
    p.add_argument("--dir", required=True)
    p.add_argument("--summary")
    p.add_argument("--json")
    p.add_argument("--no-checksum", action="store_true")
    p.set_defaults(func=cmd_merge)

    p = sub.add_parser("verify", help="compare a merged band against a reference histogram")
    p.add_argument("--dir", required=True)
    p.add_argument("--reference", required=True)
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("records", help="write the record files and the A100570 terms")
    p.add_argument("--dir")
    p.add_argument("--squares-dir", dest="squares_dir")
    p.add_argument("--out-dir", dest="out_dir", default="results-incremental")
    p.add_argument("--no-checksum", action="store_true")
    p.set_defaults(func=cmd_records)

    p = sub.add_parser("recheck", help="recompute finished segments and compare digests")
    p.add_argument("--dir", required=True)
    p.add_argument("--index", type=int, default=None)
    p.add_argument("--count", type=int, default=1)
    add_engine(p)
    p.set_defaults(func=cmd_recheck)

    p = sub.add_parser("bfile", help="write an A241922 b-file")
    p.add_argument("--lo", type=_int, default=1)
    p.add_argument("--hi", type=_int, default=100_001)
    p.add_argument("--lookback", type=_int, default=4_000_000)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_bfile)

    p = sub.add_parser("compare", help="run one segment through both engines")
    p.add_argument("--lo", type=_int, required=True)
    p.add_argument("--hi", type=_int, required=True)
    p.add_argument("--lookback", type=_int, default=4_000_000)
    p.add_argument("--bin", default=os.path.join(REPO_ROOT, "cpp/build/semiprime_segment"))
    p.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    p.add_argument("--out")
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("query", help="the engine's answer for a single n")
    p.add_argument("--n", type=_int, required=True)
    p.add_argument("--lookback", type=_int, default=None)
    p.set_defaults(func=cmd_query)

    p = sub.add_parser("published", help="check semiprime counts against a published table")
    p.add_argument("--upto", type=int, default=7)
    p.add_argument("--table",
                   default=os.path.join(REPO_ROOT, "reference/published_semiprime_counts.json"))
    p.set_defaults(func=cmd_published)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
