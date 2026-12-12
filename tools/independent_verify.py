#!/usr/bin/env python3
"""An independent referee for a finished band. Standard library only.

This program deliberately shares no code with the sieve: it imports nothing
from the ``semiprime`` package, and where it needs the engine's own answer it
asks for one over a subprocess. Shared helpers would make agreement a
tautology, so there are none.

It answers pointwise, by factoring: trial division to 10**6, then
Pollard-Brent, then a Baillie-PSW probable-prime test on what is left. A number
is a semiprime when its prime factors, counted with multiplicity, number
exactly two.

What it checks
    stored members    every n printed in a bucket really has that smallest delta
    stored exceptions every listed n really has no delta at all
    random sample     n drawn uniformly from finished segments, its independent
                      answer against the engine's own answer for the same n

What it emits
    a certificate for every n it checks. A winning delta is certified by the
    two primes p and q with p*q = n - delta**2. Minimality is certified by a
    witness for each smaller d: either that n - d**2 is prime (one prime
    factor, so not a semiprime) or three of its prime factors (so at least
    three, so not a semiprime). About a hundred bytes per n.

Usage
    python3 tools/independent_verify.py --dir runs/band28 --sample 200
    python3 tools/independent_verify.py --dir runs/band28 --members
    python3 tools/independent_verify.py --certify 106956964
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import random
import subprocess
import sys

# ---------------------------------------------------------------- arithmetic

_SMALL_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]


def _mr_witness(a: int, n: int, d: int, s: int) -> bool:
    """True when a proves n composite."""
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return False
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return False
    return True


def _jacobi(a: int, n: int) -> int:
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas_prp(n: int) -> bool:
    """Strong Lucas probable-prime test with Selfridge's parameters."""
    d = 5
    while True:
        j = _jacobi(d, n)
        if j == -1:
            break
        if j == 0 and abs(d) != n:
            return False
        d = -(d + 2) if d > 0 else -(d - 2)
    q = (1 - d) // 4
    s = 0
    k = n + 1
    while k % 2 == 0:
        k //= 2
        s += 1
    u, v, qk = 1, 1, q % n
    for bit in bin(k)[3:]:
        u, v = u * v % n, (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            u, v = ((u + v) * pow(2, -1, n)) % n, ((d * u + v) * pow(2, -1, n)) % n
            qk = qk * q % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        u, v = u * v % n, (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def is_prime(n: int) -> bool:
    """Baillie-PSW: a strong base-2 Miller-Rabin plus a strong Lucas test.

    Deterministic for every n below 2**64 (no counterexample is known at any
    size), and small n are settled by trial division first.
    """
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    if _mr_witness(2, n, d, s):
        return False
    return _strong_lucas_prp(n)


def _pollard_brent(n: int, rng: random.Random) -> int:
    """A non-trivial factor of composite, odd, non-prime-power-free n."""
    if n % 2 == 0:
        return 2
    while True:
        y, c, m = rng.randrange(1, n), rng.randrange(1, n), 128
        g = r = q = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = _gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(abs(x - ys), n)
        if g != n:
            return g


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def factorize(n: int, rng: random.Random | None = None, trial_limit: int = 1_000_000) -> list[int]:
    """Prime factors with multiplicity, ascending."""
    rng = rng or random.Random(0xC0FFEE)
    factors = []
    for p in (2, 3, 5):
        while n % p == 0:
            factors.append(p)
            n //= p
    f = 7
    wheel = (4, 2, 4, 2, 4, 6, 2, 6)
    i = 0
    while f <= trial_limit and f * f <= n:
        while n % f == 0:
            factors.append(f)
            n //= f
        f += wheel[i % 8]
        i += 1
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors.append(m)
            continue
        d = _pollard_brent(m, rng)
        stack.append(d)
        stack.append(m // d)
    factors.sort()
    return factors


def omega_at_most(n: int, cap: int = 3, rng: random.Random | None = None) -> list[int]:
    """Prime factors with multiplicity, stopping once ``cap`` are known.

    Confirming that a number is not a semiprime is cheap: three factors are
    enough, and whenever one factor is small trial division finds it at once.
    """
    rng = rng or random.Random(0xC0FFEE)
    factors = []
    m = n
    for p in (2, 3, 5):
        while m % p == 0:
            factors.append(p)
            m //= p
            if len(factors) >= cap:
                return factors
    f = 7
    wheel = (4, 2, 4, 2, 4, 6, 2, 6)
    i = 0
    while f * f <= m and f <= 1_000_000:
        while m % f == 0:
            factors.append(f)
            m //= f
            if len(factors) >= cap:
                return factors
        f += wheel[i % 8]
        i += 1
    if m > 1:
        if is_prime(m):
            factors.append(m)
        else:
            factors.extend(factorize(m, rng))
    factors.sort()
    return factors[:cap] if len(factors) > cap else factors


def is_semiprime(n: int, rng: random.Random | None = None) -> bool:
    if n < 4:
        return False
    return len(omega_at_most(n, 3, rng)) == 2


# ---------------------------------------------------------------- certificate


def certificate(n: int, max_delta: int | None = None, rng: random.Random | None = None) -> dict:
    """The smallest delta for n, with witnesses for every smaller delta."""
    rng = rng or random.Random(n * 2654435761 % (1 << 61))
    minimality = []
    delta = 0
    while n - delta * delta >= 4:
        if max_delta is not None and delta > max_delta:
            return {"n": n, "delta": None, "reason": "beyond the requested delta limit"}
        m = n - delta * delta
        factors = omega_at_most(m, 3, rng)
        if len(factors) == 2:
            return {
                "n": n,
                "delta": delta,
                "m": m,
                "p": factors[0],
                "q": factors[1],
                "minimality": minimality,
            }
        if len(factors) == 1:
            minimality.append({"d": delta, "m": m, "why": "prime", "factors": factors})
        else:
            minimality.append({"d": delta, "m": m, "why": "3+ factors", "factors": factors})
        delta += 1
    while n - delta * delta >= 0:
        minimality.append({"d": delta, "m": n - delta * delta, "why": "below 4"})
        delta += 1
    return {"n": n, "delta": -1, "reason": "no delta exists", "minimality": minimality}


def certificate_bytes(cert: dict) -> int:
    return len(json.dumps(cert, separators=(",", ":")))


# ---------------------------------------------------------------- the band


def load_band(directory: str) -> dict:
    with open(os.path.join(directory, "manifest.json")) as fh:
        mani = json.load(fh)
    segments = []
    for seg in mani["segments"]:
        with open(os.path.join(directory, seg["file"])) as fh:
            segments.append(json.load(fh))
    return {"manifest": mani, "segments": segments}


def engine_answer(n: int, python: str = sys.executable, repo: str | None = None) -> dict:
    """The engine's own answer, fetched over a subprocess so no code is shared."""
    out = subprocess.run(
        [python, "-m", "semiprime", "query", "--n", str(n)],
        capture_output=True,
        text=True,
        check=True,
        cwd=repo,
    )
    return json.loads(out.stdout.strip().splitlines()[-1])


def check_members(band: dict, verbose: bool) -> tuple[int, list[str]]:
    problems = []
    checked = 0
    for seg in band["segments"]:
        for key, members in sorted(seg["members"].items(), key=lambda kv: int(kv[0])):
            for n in members:
                cert = certificate(n)
                checked += 1
                if cert["delta"] != int(key):
                    problems.append(
                        "n=%d is stored in bucket %s, factoring says %s"
                        % (n, key, cert["delta"])
                    )
                elif verbose:
                    print("  n=%d delta=%s %d=%d*%d" % (n, key, cert["m"], cert["p"], cert["q"]))
    return checked, problems


def check_records(band: dict, verbose: bool) -> tuple[int, list[str]]:
    """Every record n in the band, re-derived by factoring.

    This proves that each listed n really has the delta claimed for it. That it
    is a record, meaning no earlier n has a larger delta, rests on the scan
    having covered every earlier n, which no pointwise check can establish.
    """
    problems = []
    checked = 0

    # Each segment stores the records of its own stretch, so a segment's first
    # entries are usually beaten by an earlier segment. Keep the ones that beat
    # everything before them; that filter is redone here rather than taken from
    # the search.
    best = -1
    records = []
    for seg in sorted(band["segments"], key=lambda s: s["lo"]):
        for n, d in seg.get("records", []):
            if d > best:
                records.append((n, d))
                best = d

    for n, d in records:
        cert = certificate(n)
        checked += 1
        if cert["delta"] != d:
            problems.append(
                "record n=%d claims delta %d, factoring says %s" % (n, d, cert["delta"])
            )
        elif verbose:
            print("  record n=%d delta=%d %d=%d*%d"
                  % (n, d, cert["m"], cert["p"], cert["q"]))
    return checked, problems


def check_exceptions(band: dict, verbose: bool) -> tuple[int, list[str]]:
    problems = []
    checked = 0
    for seg in band["segments"]:
        for n in seg["exceptions"]:
            cert = certificate(n)
            checked += 1
            if cert["delta"] != -1:
                problems.append(
                    "n=%d is stored as having no delta, factoring found delta %s"
                    % (n, cert["delta"])
                )
            elif verbose:
                print("  n=%d has no delta, %d witnesses" % (n, len(cert["minimality"])))
    return checked, problems


def check_sample(band: dict, count: int, seed: int, repo: str, verbose: bool):
    rng = random.Random(seed)
    segs = band["segments"]
    problems = []
    sizes = []
    checked = 0
    for _ in range(count):
        seg = segs[rng.randrange(len(segs))]
        n = rng.randrange(seg["lo"], seg["hi"])
        cert = certificate(n)
        sizes.append(certificate_bytes(cert))
        answer = engine_answer(n, repo=repo)
        checked += 1
        if answer.get("delta") != cert["delta"]:
            problems.append(
                "n=%d: factoring says delta %s, the engine says %s"
                % (n, cert["delta"], answer.get("delta"))
            )
        elif verbose:
            print(
                "  n=%d delta=%s %s=%s*%s (%d byte certificate)"
                % (n, cert["delta"], cert.get("m"), cert.get("p"), cert.get("q"), sizes[-1])
            )
    return checked, problems, sizes


def load_square_records(directory: str) -> list[tuple[int, int]]:
    """Merged square records, read straight out of the JSON files."""
    with open(os.path.join(directory, "manifest.json")) as fh:
        mani = json.load(fh)
    records: list[tuple[int, int]] = []
    run = -1
    for seg in sorted(mani["segments"], key=lambda s: s["index"]):
        with open(os.path.join(directory, seg["file"])) as fh:
            payload = json.load(fh)
        for m, k in payload["records"]:
            if k > run:
                records.append((int(m), int(k)))
                run = int(k)
    return records


def check_square_records(records, verbose: bool) -> tuple[int, list[str]]:
    """Re-derive each square record from primality alone.

    For n = m^2 the minimal delta is the least k with m-k and m+k both prime,
    so a record is certified by that pair of primes plus the absence of any
    smaller k. Nothing here comes from the sieve.
    """
    problems = []
    checked = 0
    for m, k in records:
        checked += 1
        if not (is_prime(m - k) and is_prime(m + k)):
            problems.append("m=%d k=%d: %d and %d are not both prime" % (m, k, m - k, m + k))
            continue
        smaller = None
        for j in range(0, k):
            if is_prime(m - j) and is_prime(m + j):
                smaller = j
                break
        if smaller is not None:
            problems.append("m=%d: k=%d claimed, but k=%d already works" % (m, k, smaller))
        elif verbose:
            print("  n=%d=%d^2 k=%d: %d and %d are prime, sum %d, no smaller k"
                  % (m * m, m, k, m - k, m + k, 2 * m))
    return checked, problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="independent referee for a semiprime band")
    ap.add_argument("--dir", help="a run directory holding manifest.json")
    ap.add_argument("--sample", type=int, default=0, help="random n to check against the engine")
    ap.add_argument("--members", action="store_true", help="check every stored bucket member")
    ap.add_argument("--exceptions", action="store_true", help="check every stored exception")
    ap.add_argument("--records", action="store_true", help="check every record in the band")
    ap.add_argument("--all", action="store_true",
                    help="records, exceptions, members and the sample")
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--repo", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--certify", type=int, help="print the full certificate for one n")
    ap.add_argument("--squares", help="a squares run directory, to check its records")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args(argv)

    if args.certify is not None:
        cert = certificate(args.certify)
        print(json.dumps(cert, indent=1))
        print("certificate is %d bytes compact" % certificate_bytes(cert))
        return 0

    if args.squares:
        records = load_square_records(args.squares)
        n, p = check_square_records(records, args.verbose)
        print("square records: %d checked by primality, %d disagreed" % (n, len(p)))
        for line in p[:20]:
            print("  " + line)
        if not p and records:
            m, k = records[-1]
            print("largest: n = %d = %d^2, k = %d, k^2 = %d, with %d = %d + %d"
                  % (m * m, m, k, k * k, 2 * m, m - k, m + k))
        return 1 if p else 0

    if not args.dir:
        ap.error("--dir is required unless --certify or --squares is given")
    band = load_band(args.dir)
    print(
        "band [%d .. %d) in %d segments"
        % (
            band["manifest"]["start"],
            max(seg["hi"] for seg in band["segments"]) if band["segments"] else 0,
            len(band["segments"]),
        )
    )
    problems: list[str] = []
    if args.all or args.records:
        n, p = check_records(band, args.verbose)
        print("records: %d checked by factoring, %d disagreed" % (n, len(p)))
        problems += p
    if args.all or args.exceptions:
        n, p = check_exceptions(band, args.verbose)
        print("exceptions: %d checked by factoring, %d disagreed" % (n, len(p)))
        problems += p
    if args.all or args.members:
        n, p = check_members(band, args.verbose)
        print("stored members: %d checked by factoring, %d disagreed" % (n, len(p)))
        problems += p
    if args.sample or args.all:
        count = args.sample or 100
        n, p, sizes = check_sample(band, count, args.seed, args.repo, args.verbose)
        print(
            "random sample: %d n checked against the engine, %d disagreed "
            "(certificates average %d bytes)"
            % (n, len(p), sum(sizes) // max(len(sizes), 1))
        )
        problems += p

    if problems:
        print("\nDISAGREEMENTS")
        for line in problems[:40]:
            print("  " + line)
        return 1
    print("\nno disagreements")
    return 0


if __name__ == "__main__":
    sys.exit(main())
