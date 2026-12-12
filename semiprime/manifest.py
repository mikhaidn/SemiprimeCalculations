"""Resumable runs: a manifest plus one small JSON file per finished segment.

A run owns a directory::

    manifest.json          width, lookback, band start, one record per segment
    seg-000000.json        histogram, exceptions, first members, timing
    seg-000001.json
    ...

Each segment file is a few kilobytes, not gigabytes, because only counts and
the first few members of each bucket are kept. Histograms merge by addition, so
a run reads the manifest, starts at the first unfinished segment and appends.
Nothing already on disk is recomputed.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
from dataclasses import dataclass

from . import version

MANIFEST_VERSION = 1
MANIFEST_NAME = "manifest.json"


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json_atomic(path: str, payload: dict) -> None:
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(payload, fh, sort_keys=True)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


@dataclass
class Run:
    """A resumable run. ``kind`` is "band" for the exhaustive scan over n, or
    "squares" for the scan over m that finds the square records."""

    directory: str
    start: int
    segment_width: int
    lookback: int
    data: dict

    @classmethod
    def open(
        cls,
        directory: str,
        start: int = 5,
        segment_width: int = 1 << 28,
        lookback: int = 4_000_000,
        kind: str = "band",
    ) -> "Run":
        os.makedirs(directory, exist_ok=True)
        path = os.path.join(directory, MANIFEST_NAME)
        if os.path.exists(path):
            with open(path) as fh:
                data = json.load(fh)
            if data.get("version") != MANIFEST_VERSION:
                raise SystemExit("manifest version %r is not supported" % data.get("version"))
            run = cls(directory, data["start"], data["segment_width"], data["lookback"], data)
            if data.get("kind", "band") != kind:
                raise SystemExit(
                    "%s holds a %r run, not a %r run"
                    % (directory, data.get("kind", "band"), kind)
                )
            mismatch = [
                name
                for name, mine, theirs in (
                    ("start", start, run.start),
                    ("segment_width", segment_width, run.segment_width),
                    ("lookback", lookback, run.lookback),
                )
                if mine is not None and mine != theirs
            ]
            if mismatch:
                raise SystemExit(
                    "this run was created with %s; pass --width/--lookback/--start to match "
                    "or point --dir at a new directory"
                    % ", ".join("%s=%s" % (n, getattr(run, n)) for n in mismatch)
                )
            return run
        data = {
            "version": MANIFEST_VERSION,
            "kind": kind,
            "code_version": version.code_version(),
            "code_versions": [
                {
                    "code_version": version.code_version(),
                    "files": version.file_hashes(),
                    "from_index": 0,
                    "recorded": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                }
            ],
            "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "start": start,
            "segment_width": segment_width,
            "lookback": lookback,
            "segments": [],
        }
        run = cls(directory, start, segment_width, lookback, data)
        run.save()
        return run

    # -- geometry ---------------------------------------------------------
    def segment_bounds(self, index: int) -> tuple[int, int]:
        """Segments sit on a fixed grid of multiples of the width.

        Segment ``i`` covers ``[i*W, (i+1)*W)``, clipped at the band start, so a
        power-of-two width lands exactly on 2**28 and 2**30 and the grid does
        not shift when a later run uses a different width.
        """
        lo = max(self.start, index * self.segment_width)
        return lo, (index + 1) * self.segment_width

    @property
    def done_indices(self) -> set[int]:
        return {seg["index"] for seg in self.data["segments"]}

    @property
    def frontier(self) -> int:
        """Top of the contiguous run of finished segments."""
        return self.next_index() * self.segment_width

    def next_index(self) -> int:
        done = self.done_indices
        i = self.start // self.segment_width
        while i in done:
            i += 1
        return i

    @property
    def kind(self) -> str:
        return self.data.get("kind", "band")

    def segment_path(self, index: int) -> str:
        prefix = "sq" if self.kind == "squares" else "seg"
        return os.path.join(self.directory, "%s-%06d.json" % (prefix, index))

    # -- code version -----------------------------------------------------
    def code_matches(self) -> bool:
        return self.data.get("code_version") == version.code_version()

    def accept_code_version(self) -> None:
        """Record the current code as the one later segments were built with."""
        now = version.code_version()
        self.data["code_version"] = now
        self.data.setdefault("code_versions", []).append(
            {
                "code_version": now,
                "files": version.file_hashes(),
                "from_index": self.next_index(),
                "recorded": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "revalidated_against": self.data["segments"][0]["index"]
                if self.data["segments"]
                else None,
            }
        )
        self.save()

    # -- recording --------------------------------------------------------
    def save(self) -> None:
        write_json_atomic(os.path.join(self.directory, MANIFEST_NAME), self.data)

    def record(self, index: int, engine: str) -> None:
        path = self.segment_path(index)
        with open(path) as fh:
            payload = json.load(fh)
        lo, hi = self.segment_bounds(index)
        lo_key, hi_key = ("lo_m", "hi_m") if self.kind == "squares" else ("lo", "hi")
        payload = dict(payload, lo=payload[lo_key], hi=payload[hi_key])
        if payload["lo"] != lo or payload["hi"] != hi:
            raise SystemExit(
                "segment %d on disk covers [%d, %d), manifest expects [%d, %d)"
                % (index, payload["lo"], payload["hi"], lo, hi)
            )
        entry = {
            "index": index,
            "lo": lo,
            "hi": hi,
            "engine": engine,
            "seconds": payload.get("seconds"),
            "max_delta": payload.get("max_delta"),
            "exceptions": len(payload.get("exceptions", [])),
            "deep": len(payload.get("deep", [])),
            "semiprimes": payload.get("histogram", {}).get("0"),
            "records": len(payload.get("records", [])),
            "max_k": (payload.get("records") or [[0, None]])[-1][1]
            if self.kind == "squares"
            else None,
            "digest": payload["digest"],
            "file": os.path.basename(path),
            "sha256": _sha256(path),
        }
        self.data["segments"] = [s for s in self.data["segments"] if s["index"] != index] + [entry]
        self.data["segments"].sort(key=lambda s: s["index"])
        self.save()

    # -- merging ----------------------------------------------------------
    def merge(self, check: bool = True) -> dict:
        histogram: dict[int, int] = {}
        members: dict[int, list[int]] = {}
        exceptions: list[int] = []
        deep: list[int] = []
        records: list[tuple[int, int]] = []
        record_run = -1
        covered = 0
        seconds = 0.0
        for seg in self.data["segments"]:
            path = os.path.join(self.directory, seg["file"])
            if check and _sha256(path) != seg["sha256"]:
                raise SystemExit("%s does not match its checksum in the manifest" % seg["file"])
            with open(path) as fh:
                payload = json.load(fh)
            for key, count in payload["histogram"].items():
                histogram[int(key)] = histogram.get(int(key), 0) + count
            for key, vals in payload.get("members", {}).items():
                kept = members.setdefault(int(key), [])
                if len(kept) < 15:
                    kept.extend(vals[: 15 - len(kept)])
            exceptions.extend(payload.get("exceptions", []))
            deep.extend(payload.get("deep", []))
            for n, d in payload.get("records", []):
                if d > record_run:
                    records.append((int(n), int(d)))
                    record_run = d
            covered += payload["hi"] - payload["lo"]
            seconds += payload.get("seconds") or 0.0
        return {
            "start": self.start,
            "frontier": self.frontier,
            "covered": covered,
            "segments": len(self.data["segments"]),
            "seconds": seconds,
            "histogram": histogram,
            "members": members,
            "exceptions": sorted(exceptions),
            "deep": sorted(deep),
            "records": records,
        }


def merge_squares(run: "Run", check: bool = True) -> dict:
    """Add up the finished windows of a squares run."""
    records: list[tuple[int, int]] = []
    khist: dict[int, int] = {}
    run_max = -1
    scanned = 0
    seconds = 0.0
    unresolved = 0
    unresolved_m: list[int] = []
    for seg in run.data["segments"]:
        path = os.path.join(run.directory, seg["file"])
        if check and _sha256(path) != seg["sha256"]:
            raise SystemExit("%s does not match its checksum in the manifest" % seg["file"])
        with open(path) as fh:
            payload = json.load(fh)
        for m, k in payload["records"]:
            if k > run_max:
                records.append((int(m), int(k)))
                run_max = int(k)
        for key, count in payload["k_histogram"].items():
            khist[int(key)] = khist.get(int(key), 0) + count
        scanned += payload["hi_m"] - payload["lo_m"]
        seconds += payload.get("seconds") or 0.0
        unresolved += payload.get("unresolved", 0)
        unresolved_m.extend(payload.get("unresolved_m", []))
    return {
        "start_m": run.start,
        "frontier_m": run.frontier,
        "windows": len(run.data["segments"]),
        "scanned": scanned,
        "seconds": seconds,
        "records": records,
        "k_histogram": khist,
        "unresolved": unresolved,
        "unresolved_m": sorted(unresolved_m)[:64],
    }


def summary_text(totals: dict, band_hi: int | None = None) -> str:
    """The merged result in the shape of the committed summary files."""
    hi = band_hi if band_hi is not None else totals["frontier"]
    out = [
        "This is from the range [%d .. %d], finding the smallest integer "
        "delta^2 such that n-delta^2 is a semiprime" % (totals["start"], hi),
        "------------------------------------------------------------------",
        "There are %d numbers that are not a squared distance away from any semiprime:"
        % len(totals["exceptions"]),
        " |____%s" % totals["exceptions"],
    ]
    if totals["deep"]:
        out.append(
            "There are %d numbers that need a deeper lookback than this run used:"
            % len(totals["deep"])
        )
        out.append(" |____%s" % totals["deep"][:15])
    for delta in sorted(totals["histogram"]):
        count = totals["histogram"][delta]
        out.append(
            "There are %d numbers that are %d^2 (%d) distance away:"
            % (count, delta, delta * delta)
        )
        members = totals["members"].get(delta, [])
        if count < 15:
            out.append(" |____%s" % members[:count])
        else:
            out.append("\\ These are the first 15:")
            out.append(" |____%s" % members[:15])
    return "\n".join(out) + "\n"


def compare_to_reference(totals: dict, reference: dict) -> list[str]:
    """Differences against a reference histogram; empty list means identical."""
    problems = []
    ref_hist = {int(k): v for k, v in reference["histogram"].items()}
    mine = totals["histogram"]
    for delta in sorted(set(ref_hist) | set(mine)):
        a, b = ref_hist.get(delta), mine.get(delta)
        if a != b:
            problems.append("delta %d: reference %s, this run %s" % (delta, a, b))
    if sorted(reference["exceptions"]) != totals["exceptions"]:
        problems.append(
            "exceptions: reference %s, this run %s"
            % (sorted(reference["exceptions"]), totals["exceptions"])
        )
    if totals["deep"]:
        problems.append("%d numbers exceeded the lookback window" % len(totals["deep"]))
    return problems
