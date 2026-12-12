# Design notes

## The problem

For each integer n, find the smallest delta >= 0 such that `n - delta^2` is a
semiprime, a product of exactly two primes counted with multiplicity, so 4 and 9
count. The outputs are the delta histogram, the n with no delta at all, and the
record progression: each n whose delta beats every n before it.

The original Python search (`semiprimesieve.py`, `testing.py`, `runTesting.py`)
reached 2^30. Those files are still here and still work; nothing below replaces
them.

## Why it stopped at 2^30

The old sieve keeps two Python lists of length n+1, then encodes the flags as one
character per integer and decodes the whole file into a string in every worker.
At 2^30 that is tens of gigabytes of Python objects, and a run that is
interrupted starts again from zero. The cost was not the arithmetic.

## What changed

**One bit per integer.** The sieve is a packed bitset: numpy `uint8` in Python,
`vector<uint64_t>` in C++. 2^32 integers take 512 MB of bits instead of roughly
70 bytes each.

**A segmented sieve.** A window `[a, b)` is sieved by dividing out every prime
p <= isqrt(b-1), counting the factors removed and keeping the surviving
cofactor. Then n is a semiprime exactly when the count plus one for a surviving
cofactor above 1 equals two: the cofactor must be prime, because anything
composite would have had a factor below isqrt(b).

**Delta on the outside.** For a chunk of n, the scan tries delta = 0 for all of
them, then delta = 1 for those still unresolved, and so on, with a bitmap of
what is left. Each pass walks memory forwards. The old order, n on the outside,
jumps backwards by delta^2 for every n. The work is limited by memory bandwidth,
so the access pattern is most of the speed.

**A lookback window.** `n - delta^2` can fall below the start of a segment, so a
segment sieves 4 million integers below itself as well. The largest delta seen
in the exhaustive range is 720, which needs 518400, so the window is generous;
anything that would exceed it is reported as "beyond lookback" rather than being
quietly missed, and the segment's invariants fail.

## Resumability

Segments sit on a fixed grid: segment i covers
`[max(start, i*W), (i+1)*W)`. The width is recorded in the manifest, and
powers of two land exactly on 2^28, 2^30, 2^32 and so on.

One worker computes one segment into its own file. Only when that file is
complete is it folded into the manifest, with its SHA-256 and its digest. The
manifest is written to a temporary file, fsynced and renamed into place.

The consequences are the ones that matter for a job that is given a time budget
and killed when it runs out:

- a segment cut off part way through is thrown away and recomputed;
- anything in the manifest is finished;
- there is no partial state to repair, and no segment that is half counted.

The runner takes a budget, starts whole segments while it estimates another will
fit, and exits once the ones in flight finish. Losing a few minutes to a stop is
the correct outcome. Work recorded as finished when it was not would be a real
failure, which is why every segment checks two invariants before it is written:
bucket counts plus exceptions plus beyond-lookback account for every n in the
segment, and the zero bucket equals the number of semiprimes in the segment.

## Verification

Speed is worth nothing if the answers cannot be trusted, so there are five
independent checks, in increasing strength.

**Invariants, free, every segment.** The two above. They catch a lost chunk, a
double-counted n, or a sieve that disagrees with itself.

**Digests, cheap, any time.** Each segment has a SHA-256 over a canonical text
form of its results. It does not depend on the number of threads, the number of
workers, the chunk size or the sub-window, so the same range always gives the
same digest. The band digest is additionally independent of the segment width,
so the same range cut into different pieces must agree. Checked: 2^32 in 64
segments of 2^26 and in 4 segments of 2^30 both give
`4b53544b776d3bddc5acc66fa7e40f6acf1d8023640021fda872a10abb588c08`.

This is also how the C++ port was accepted: the two implementations must produce
the same digest for the same range, byte for byte. That check earned its keep
immediately. The Python scan reported 220 records for `[5, 2^24)` where C++
reported 33, because the running maximum from earlier chunks was applied only to
the first element of each chunk, so every chunk boundary emitted spurious
records. The C++ version was right. Without the digest comparison, a wrong
record list would have looked perfectly plausible.

**An independent referee, pointwise.** `tools/independent_verify.py` shares no
code with the search, which a test asserts. It factors numbers itself, by trial
division to 10^6, then Pollard-Brent, then Baillie-PSW for primality, and
re-derives the answer for every record, every exception, every stored bucket
member, and a random sample of ordinary n. It fetches the engine's answer over a
subprocess so nothing is imported.

It also emits certificates: the two primes whose product is `n - delta^2`, and
for each smaller d a reason d fails, either that `n - d^2` is prime, or three of
its prime factors, or that it is below 4. About 350 bytes each as measured, so a
claim can be checked by someone who runs none of this.

**Published sequences, external.** The number of semiprimes below 10^k is
checked against OEIS A066265, and agrees at every power from 10^2 to 10^8
(17,427,258 at 10^8). The delta values are checked against A241922's published
terms, the exceptions against A100570, and the square scan against A047160's
published terms and record progression. The tests carry those published values
as literals with their source.

A disagreement with a published value is a finding, not something to adjust
away. Neither side gets quietly edited to match the other.

**The two scans against each other.** A record of the exhaustive scan that
happens to be a square must also be a record of the square-only scan, with the
same delta, since beating every n below it means beating every square below it.
The two share no code and work in opposite directions. All 19 square records of
the exhaustive range are present in the square scan with the same delta.

## Squares, and why they get their own scan

For `n = m^2`, `m^2 - k^2 = (m-k)(m+k)`, which is a semiprime exactly when both
factors are prime: `m-k = 1` leaves a single prime, and a composite factor
leaves at least three. So the answer for a square is the smallest k with `m-k`
and `m+k` both prime, which is a Goldbach partition of 2m with the largest
spread, and it is A047160(m).

Scanning m to M covers n to M^2, a square root of the work. That is why the
square scan is at m = 2.5*10^9, meaning n near 6.4*10^18, while the exhaustive
scan is at 2^33.

Two exact prunings make it fast. Only one parity of k can work, since `m-k = 2`
forces `m+k = 2m-2`, which is even and above 2. The same argument at 3 fixes k
mod 3: if m is not a multiple of 3 then k must be, and if m is a multiple of 3
then k must not be. Both are guarded by `m > max_k + 3` so that `m-k = 3`
cannot be the answer being discarded. The digests were unchanged by both, in
both implementations.

This is where the interesting numbers live. Every record above 10^5 that the
exhaustive scan has found is a square, and the only non-square record above 10^5
in the whole range to 2^33 is n = 426364 with delta 91.

## The C++ port

The hot loop divides by small primes. Division is slow, so each odd prime p
carries its inverse mod 2^64: n is divisible by p exactly when
`n * inv <= UINT64_MAX / p`, and then `n / p == n * inv`. p = 2 uses a count of
trailing zeros. Threads split a segment into sub-windows; records are collected
per chunk as local prefix maxima and merged in chunk order with a running
maximum, which is what makes the result independent of how the work was divided.

Measured on four cores: 23.6 million n per second on one thread, 92 to 106
million on four, against 6.0 million for the numpy Python engine. The range to
2^32 takes about 35 seconds of four-core time, where the original search took
hours to reach 2^30.

The Python engine is kept, and the tests require the two to agree, so there is
always a reference implementation that needs no compiler.

## What is where

    semiprime/bits.py      packed bitsets
    semiprime/sieve.py     the segmented semiprime sieve
    semiprime/scan.py      the delta scan, histogram, exceptions, records
    semiprime/digest.py    canonical digests
    semiprime/engine.py    one segment, with its invariants
    semiprime/squares.py   the square-only scan over m
    semiprime/manifest.py  the grid, the manifest, checkpointing, merging
    semiprime/status.py    the current-state file
    semiprime/version.py   hashes of the files that decide the output
    semiprime/oeis.py      sequence conventions, b-files, record splitting
    semiprime/cli.py       the commands
    cpp/                   the same engine and square scan in C++
    tools/                 the independent referee
    tests/                 everything above, against brute force and published terms
    reference/             the committed 2^28 and 2^30 results, parsed, plus
                           the published semiprime counts with their source

## Known limits

- One file per segment in one directory, and the current-state file re-reads
  them all. 1024 files by 2^40 at 2^30 per segment is fine; much further wants a
  wider grid in a fresh run directory, or a cached rollup in the manifest.
- The square scan has a ceiling on k, 16384 as the job runs it. Any m needing
  more is reported as unresolved rather than guessed. The largest so far is
  7107.
- The lookback window is 4 million, which covers delta up to 2000.
- n = m^2 passes what an unsigned 64-bit integer holds at m = 4,294,967,295, and
  the square scan is at m = 3.19 billion. The scan itself works in m and k and
  never forms m^2, so nothing here wraps, and the Python side is
  arbitrary-precision; every window's result carries `n_fits_64_bit` so a reader
  knows when its own arithmetic needs to be wider, and the C++ scan refuses the
  two ranges where its own arithmetic would overflow rather than wrapping.
- `code_version` hashes only the eight files that decide the output, so a change
  to the CLI or the runner does not invalidate a run. A change that does alter
  output causes the next run to recompute a finished segment and compare before
  appending, and to refuse if the digests differ.
