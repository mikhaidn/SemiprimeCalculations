"""Resumable semiprime distance search.

For each integer n, find the smallest delta >= 0 such that n - delta**2 is a
semiprime, and report how many n fall in each delta bucket.

Modules:
    bits      packed bitset, one bit per integer
    sieve     segmented semiprime bit sieve
    scan      the delta scan, delta on the outside
    digest    canonical digests, so results can be compared rather than trusted
    engine    one segment end to end, with its invariants checked
    manifest  resumable runs and merging
    cli       command line driver

The independent referee lives outside this package, in tools/, and shares no
code with it on purpose.
"""

__all__ = ["bits", "sieve", "scan", "digest", "engine", "manifest"]
