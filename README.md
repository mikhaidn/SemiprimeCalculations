# SemiprimeCalculations
High level summary:
Generate sieve for as many numbers as you want to test, store the results as a binary string, or encode the information into 64 bits for future refrence.

for each integer, n,test if n -∆^2 is a semiprime for increasing ∆ until n-∆^2 <=0

store and print results


SETUP
set up configs in runTesting to determine how many threads and integers to test

double check file sources in runTesting and testing.py

ONCE ALL IS SET UP, run `python3 runtesting.py` to start generating results

`TODO: command line, add classes for extensibility, parallelize the sieve method`


-----
Step 1, semiprimesieve.py

Step 2, add options in runTesting.py

Step 3, double check file sources in both runtesting and testing.py

Encoding comes from here: https://stackoverflow.com/questions/5940416/compress-a-series-of-1s-and-0s-into-the-shortest-possible-ascii-string

Semiprime sieve method idea (needed to be corrected): https://www.geeksforgeeks.org/print-all-semi-prime-numbers-less-than-or-equal-to-n/


-----

## The incremental search

`semiprime/` and `cpp/` are a second implementation of the same computation,
added alongside the original files above, which still work and are unchanged.
It exists for three reasons: the old search could not be resumed, so an
interrupted run started again from zero; one Python integer per n put a ceiling
on the range; and there was no way to check a result except to run it again.

What it does differently:

- **One bit per integer, sieved in segments.** 2^32 integers take 512 MB of
  bits. The scan tries each delta across a chunk of n rather than each n across
  its deltas, so memory is read forwards.
- **Resumable.** Segments sit on a fixed grid. A segment is folded into a
  manifest, with its checksum, only once its file is complete, so a run that is
  cut off loses that segment and nothing else. Given a time budget it does as
  many whole segments as fit and exits.
- **Checkable.** Every segment has a digest that does not depend on how the work
  was divided, so the same range always gives the same digest, and a C++ run and
  a Python run of the same range must agree byte for byte. An independent
  verifier that shares no code re-derives answers by factoring and prints
  certificates. Counts and terms are checked against published sequences.
- **Squares separately.** For `n = m^2` the answer is a Goldbach partition of 2m
  with the largest spread, which costs a square root of the work, so that scan
  reaches n near 6*10^18.

`CURRENT.md` is the current state: what the results show so far, with a plot
(`CURRENT-records.svg`), then how far each search has got, the record
progression, the numbers that are not a square plus a semiprime, and the
digests. It is rewritten by the search itself, findings included.

Where the two implementations have been compared they agree: the 2^28 and 2^30
results in `Summary of 2^28 results` and `results-november-m1max64gb.txt` are
reproduced exactly, histogram, exceptions and all.

### Running it

    python3 -m semiprime run --dir runs/band --to 2**34 --budget 600
    python3 -m semiprime squares --dir runs/squares --to-m 4000000000 --budget 600
    python3 -m semiprime status --dir runs/band
    python3 -m semiprime current --dir runs/band --squares-dir runs/squares --out CURRENT.md
    python3 tools/independent_verify.py --dir runs/band --all --sample 40
    python3 -m pytest tests -q

Both commands resume from wherever the manifest says they got to, so they can be
run again with a new budget and nothing is repeated. The C++ engine is the
default and is built with:

    cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release && cmake --build cpp/build -j

Add `--engine python` to run without it, which gives the same digests at about a
quarter of the speed. `docs/DESIGN.md` explains how it works and what has been
checked against what.
