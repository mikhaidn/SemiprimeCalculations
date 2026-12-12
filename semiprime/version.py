"""The code version a run was computed with.

A band is built over many sessions, so a run has to notice that the code
changed. The version is a hash of the sources that decide the output: the
Python engine and the C++ sources. A run whose code version differs from the
manifest refuses to append until a finished segment has been recomputed and its
digest still matches, which is the only evidence that matters.
"""

from __future__ import annotations

import hashlib
import os

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Files whose contents can change a result. Timings and CLI niceties are not
# included on purpose, so an unrelated edit does not stop a scheduled run.
VERSIONED = (
    "semiprime/bits.py",
    "semiprime/sieve.py",
    "semiprime/scan.py",
    "semiprime/digest.py",
    "semiprime/engine.py",
    "cpp/semiprime_segment.cpp",
    "cpp/square_records.cpp",
    "cpp/sha256.h",
)


def file_hashes(root: str | None = None) -> dict:
    root = root or REPO_ROOT
    out = {}
    for rel in VERSIONED:
        path = os.path.join(root, rel)
        if not os.path.exists(path):
            out[rel] = None
            continue
        with open(path, "rb") as fh:
            out[rel] = hashlib.sha256(fh.read()).hexdigest()[:16]
    return out


def code_version(root: str | None = None) -> str:
    hashes = file_hashes(root)
    text = "\n".join("%s %s" % (rel, hashes[rel]) for rel in VERSIONED)
    return hashlib.sha256(text.encode()).hexdigest()[:16]
