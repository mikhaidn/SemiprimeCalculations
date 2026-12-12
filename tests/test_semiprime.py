"""Correctness first: everything here is checked against something external to
the code under test, either trial division, a brute-force loop, or a published
OEIS value.

    python3 -m pytest tests -q
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from semiprime import bits, digest, engine, manifest, oeis, scan, sieve, squares  # noqa: E402
import independent_verify as referee  # noqa: E402

CPP_SEGMENT = os.path.join(ROOT, "cpp", "build", "semiprime_segment")
CPP_SQUARES = os.path.join(ROOT, "cpp", "build", "square_records")


# ------------------------------------------------------------------ the sieve


def test_sieve_matches_trial_division():
    primes = sieve.primes_upto(200)
    flags = sieve.semiprime_flags(0, 5000, primes)
    expected = [sieve.is_semiprime_slow(n) for n in range(5000)]
    assert list(map(bool, flags)) == expected


def test_sieve_window_is_independent_of_where_it_starts():
    primes = sieve.primes_upto(200)
    whole = sieve.semiprime_flags(0, 4000, primes)
    for a, b in ((0, 1000), (1000, 2000), (2731, 3999)):
        assert np.array_equal(sieve.semiprime_flags(a, b, primes), whole[a:b])


def test_packed_bits_round_trip():
    band = sieve.sieve_band(0, 4096, sub_window=512)
    for n in (4, 6, 9, 10, 12, 25, 49, 100, 4095):
        got = bool(bits.get(band, 0, np.array([n]))[0])
        assert got == sieve.is_semiprime_slow(n), n
    assert bits.count_range(band, 0, 5, 4096) == sum(
        sieve.is_semiprime_slow(n) for n in range(5, 4096)
    )


def test_primes_upto_stops_at_the_limit():
    assert sieve.primes_upto(10).tolist() == [2, 3, 5, 7]
    assert sieve.primes_upto(11).tolist() == [2, 3, 5, 7, 11]


# ------------------------------------------------------------------- the scan


def test_delta_scan_matches_brute_force():
    band = sieve.sieve_band(0, 1 << 13, sub_window=1 << 10)
    result = scan.scan_range(band, 0, 5, 1 << 13, 4_000_000, chunk=500)
    expected: dict[int, int] = {}
    exceptions = []
    for n in range(5, 1 << 13):
        d = scan.smallest_delta_slow(n)
        if d < 0:
            exceptions.append(n)
        else:
            expected[d] = expected.get(d, 0) + 1
    assert result.histogram == expected
    assert result.exceptions == exceptions


def test_exceptions_are_the_tail_of_a100570():
    band = sieve.sieve_band(0, 1 << 11, sub_window=1 << 9)
    result = scan.scan_range(band, 0, 5, 1 << 11, 4_000_000, chunk=97)
    assert oeis.a100570_terms(result.exceptions) == [
        1, 2, 3, 12, 17, 28, 32, 72, 108, 117, 297, 657
    ]


def test_first_members_of_each_bucket_are_the_smallest():
    band = sieve.sieve_band(0, 1 << 12, sub_window=1 << 9)
    result = scan.scan_range(band, 0, 5, 1 << 12, 4_000_000, chunk=131)
    for delta, members in result.members.items():
        smallest = min(
            n for n in range(5, 1 << 12) if scan.smallest_delta_slow(n) == delta
        )
        assert members[0] == smallest


def test_records_are_a_prefix_maximum():
    band = sieve.sieve_band(0, 1 << 14, sub_window=1 << 10)
    result = scan.scan_range(band, 0, 5, 1 << 14, 4_000_000, chunk=1000)
    deltas = {n: scan.smallest_delta_slow(n) for n in range(5, 1 << 14)}
    expected = []
    run = -1
    for n in range(5, 1 << 14):
        if deltas[n] > run:
            expected.append((n, deltas[n]))
            run = deltas[n]
    assert result.records == expected


# --------------------------------------------------------------- the digest


@pytest.mark.parametrize("chunk,sub_window", [(1 << 20, 1 << 23), (997, 1 << 10), (64, 512)])
def test_digest_does_not_depend_on_chunking(chunk, sub_window):
    base = engine.run_segment(5, 1 << 16, 4_000_000)
    other = engine.run_segment(5, 1 << 16, 4_000_000, sub_window=sub_window, chunk=chunk)
    assert base["digest"] == other["digest"]


def test_segment_invariants_hold():
    payload = engine.run_segment(5, 1 << 16, 4_000_000)
    counted = (
        sum(payload["histogram"].values())
        + len(payload["exceptions"])
        + len(payload["deep"])
    )
    assert counted == (1 << 16) - 5
    assert payload["histogram"]["0"] == payload["semiprimes"]


def test_band_digest_does_not_depend_on_segment_width(tmp_path):
    totals = []
    for width in (1 << 12, 1 << 13):
        run = manifest.Run.open(
            str(tmp_path / ("w%d" % width)), start=5, segment_width=width, lookback=4_000_000
        )
        index = run.next_index()
        while run.segment_bounds(index)[1] <= 1 << 15:
            lo, hi = run.segment_bounds(index)
            manifest.write_json_atomic(
                run.segment_path(index), engine.run_segment(lo, hi, run.lookback)
            )
            run.record(index, "python")
            index += 1
        totals.append(digest.digest_of_totals(run.merge()))
    assert totals[0] == totals[1]


# ---------------------------------------------------------------- resuming


def test_a_resumed_run_matches_one_that_was_never_interrupted(tmp_path):
    def band_to(directory, limit):
        run = manifest.Run.open(directory, start=5, segment_width=1 << 12, lookback=4_000_000)
        index = run.next_index()
        while run.segment_bounds(index)[1] <= limit:
            lo, hi = run.segment_bounds(index)
            manifest.write_json_atomic(
                run.segment_path(index), engine.run_segment(lo, hi, run.lookback)
            )
            run.record(index, "python")
            index += 1
        return run

    one_go = band_to(str(tmp_path / "once"), 1 << 15)
    stopped = band_to(str(tmp_path / "twice"), 1 << 14)
    resumed = band_to(str(tmp_path / "twice"), 1 << 15)
    assert resumed.frontier == one_go.frontier == 1 << 15
    assert digest.digest_of_totals(resumed.merge()) == digest.digest_of_totals(one_go.merge())
    # And the second run recomputed nothing it already had.
    assert len(stopped.data["segments"]) < len(resumed.data["segments"])


def test_a_partial_segment_is_not_recorded(tmp_path):
    run = manifest.Run.open(str(tmp_path / "band"), start=5, segment_width=1 << 12,
                            lookback=4_000_000)
    with pytest.raises(Exception):
        run.record(run.next_index(), "python")  # nothing written yet
    assert run.data["segments"] == []
    assert run.frontier == 0


def test_a_tampered_segment_file_is_caught(tmp_path):
    run = manifest.Run.open(str(tmp_path / "band"), start=5, segment_width=1 << 12,
                            lookback=4_000_000)
    index = run.next_index()
    lo, hi = run.segment_bounds(index)
    manifest.write_json_atomic(run.segment_path(index), engine.run_segment(lo, hi, run.lookback))
    run.record(index, "python")
    with open(run.segment_path(index)) as fh:
        payload = json.load(fh)
    payload["histogram"]["0"] += 1
    manifest.write_json_atomic(run.segment_path(index), payload)
    with pytest.raises(SystemExit):
        run.merge(check=True)


def test_the_manifest_records_a_code_version(tmp_path):
    run = manifest.Run.open(str(tmp_path / "band"), start=5, segment_width=1 << 12,
                            lookback=4_000_000)
    assert run.code_matches()
    run.data["code_version"] = "0000000000000000"
    assert not run.code_matches()


# ----------------------------------------------------- published OEIS values


def test_b241922_matches_the_published_b_file():
    # Spot values read from https://oeis.org/A241922/b241922.txt
    published = {
        1: 2, 2: 2, 3: 2, 4: 0, 5: 1, 6: 0, 7: 1, 8: 4, 9: 0, 10: 0,
        11: 1, 12: 2, 13: 4, 14: 0, 15: 0, 16: 1, 17: 2, 18: 4, 19: 4, 20: 16,
        100: 9, 105: 36, 109: 16, 113: 36, 114: 49, 136: 25,
        500: 49, 504: 169, 507: 25, 508: 81,
        556: 289, 996: 1, 997: 4, 998: 0, 999: 1, 1000: 49,
    }
    band = sieve.sieve_band(0, 1 << 11, sub_window=1 << 9)
    deltas = scan.delta_array(band, 0, 1, 1 << 11, 4_000_000)
    for n, expected in published.items():
        assert oeis.a241922(int(deltas[n - 1])) == expected, n
    # a(556) = 289 is the largest value in the published range.
    assert max(oeis.a241922(int(deltas[n - 1])) for n in range(1, 1001)) == 289


def test_square_scan_matches_the_published_a047160_terms():
    # https://oeis.org/A047160, first 30 terms, offset 2.
    published = [0, 0, 1, 0, 1, 0, 3, 2, 3, 0, 1, 0, 3, 2, 3, 0, 1, 0, 3, 2,
                 9, 0, 5, 6, 3, 4, 9, 0, 1, 0]
    mine = []
    for m in range(2, 32):
        payload = squares.scan_m_range(m, m + 1)
        keys = list(payload["k_histogram"])
        mine.append(int(keys[0]))
    assert mine == published


def test_square_records_agree_with_the_minimal_delta_from_the_sieve():
    """The reduction itself: for n = m^2 the sieve and the m-scan must agree."""
    payload = squares.scan_m_range(2, 400)
    band = sieve.sieve_band(0, 400 * 400, sub_window=1 << 16)
    for m, k in payload["records"]:
        n = m * m
        answer = scan.scan_range(band, 0, n, n + 1, 4_000_000, chunk=1)
        assert answer.max_delta == k, (m, k, answer.max_delta)


def test_published_semiprime_counts(tmp_path):
    with open(os.path.join(ROOT, "reference", "published_semiprime_counts.json")) as fh:
        table = json.load(fh)
    for power in (2, 3, 4, 5):
        assert engine.band_semiprime_count(10**power) == table["counts"][str(power)]


# ------------------------------------------------------- independent referee


def test_the_referee_is_not_using_the_sieve():
    source = open(os.path.join(ROOT, "tools", "independent_verify.py")).read()
    assert "from semiprime" not in source
    assert "import semiprime" not in source


def test_referee_agrees_with_the_engine_on_a_small_range():
    band = sieve.sieve_band(0, 1 << 12, sub_window=1 << 9)
    deltas = scan.delta_array(band, 0, 5, 1 << 12, 4_000_000)
    for n in range(5, 1 << 12, 37):
        cert = referee.certificate(n)
        assert cert["delta"] == int(deltas[n - 5]), n


def test_referee_certificates_prove_what_they_claim():
    for n in (5, 20, 45, 556, 1152, 426364):
        cert = referee.certificate(n)
        assert cert["delta"] >= 0
        assert cert["p"] * cert["q"] == n - cert["delta"] ** 2
        assert referee.is_prime(cert["p"]) and referee.is_prime(cert["q"])
        for witness in cert["minimality"]:
            m = n - witness["d"] ** 2
            assert m == witness["m"]
            if witness["why"] == "prime":
                assert referee.is_prime(m)
            else:
                product = 1
                for f in witness["factors"]:
                    product *= f
                assert m % product == 0 and len(witness["factors"]) >= 3


def test_referee_confirms_the_nine_exceptions_have_no_delta():
    for n in (12, 17, 28, 32, 72, 108, 117, 297, 657):
        assert referee.certificate(n)["delta"] == -1


# -------------------------------------------------------------- the C++ port


@pytest.mark.skipif(not os.path.exists(CPP_SEGMENT), reason="C++ engine not built")
@pytest.mark.parametrize("threads,chunk", [(1, 1 << 22), (4, 1 << 16), (3, 64)])
def test_cpp_segment_digest_matches_python(tmp_path, threads, chunk):
    out = str(tmp_path / "seg.json")
    subprocess.run([CPP_SEGMENT, "--lo", "5", "--hi", str(1 << 18), "--lookback", "4000000",
                    "--threads", str(threads), "--chunk", str(chunk), "--out", out], check=True)
    with open(out) as fh:
        theirs = json.load(fh)
    mine = engine.run_segment(5, 1 << 18, 4_000_000)
    assert theirs["digest"] == mine["digest"]
    assert theirs["records"] == [[n, d] for n, d in mine["records"]]


@pytest.mark.skipif(not os.path.exists(CPP_SQUARES), reason="C++ square scan not built")
def test_cpp_square_digest_matches_python(tmp_path):
    out = str(tmp_path / "sq.json")
    subprocess.run([CPP_SQUARES, "--lo-m", "2", "--hi-m", "20000", "--threads", "4",
                    "--window", "1024", "--out", out], check=True)
    with open(out) as fh:
        theirs = json.load(fh)
    mine = squares.scan_m_range(2, 20000)
    assert theirs["digest"] == mine["digest"]


def test_referee_checks_the_record_list(tmp_path):
    run = manifest.Run.open(str(tmp_path / "band"), start=5, segment_width=1 << 12,
                            lookback=4_000_000)
    for index in range(4):
        lo, hi = run.segment_bounds(index)
        manifest.write_json_atomic(run.segment_path(index),
                                   engine.run_segment(lo, hi, run.lookback))
        run.record(index, "python")
    band = referee.load_band(str(tmp_path / "band"))
    checked, problems = referee.check_records(band, False)
    assert problems == []
    assert checked == len(run.merge()["records"])


def test_status_cross_check_catches_a_mismatch():
    from semiprime import status
    band = {"records": [(4, 0), (16, 1), (45, 6)]}
    squares = {"records": [(2, 0), (4, 1)], "frontier_m": 100}
    agree, disagree = status.cross_check(band, squares)
    assert agree == 2 and disagree == []          # 45 is not a square, so skipped
    squares["records"] = [(2, 0), (4, 9)]
    agree, disagree = status.cross_check(band, squares)
    assert agree == 1 and disagree == [(16, 1, 9)]


def test_findings_follow_the_records_rather_than_going_stale():
    from semiprime import status
    band = {"records": [(1152, 19), (426364, 91), (817216, 93), (1240996, 117)],
            "exceptions": [], "frontier": 2_000_000}
    squares = {"records": [(904, 93), (1114, 117), (1691, 120)], "frontier_m": 2000}
    text = "\n".join(status.findings(band, squares))
    assert "Squares hold every record from n = 817216 on" in text
    assert "last 2 of 4" in text and "n = 426364 (delta 91)" in text
    assert "3 of 3 have 3 not dividing m" in text
    # A non-square record arriving later must change the sentence, not hide.
    band["records"].append((1500000, 130))
    text = "\n".join(status.findings(band, squares))
    assert "The current record, n = 1500000 (delta 130), is not a square" in text
    assert "Squares hold" not in text


def test_growth_fit_recovers_a_known_power():
    from semiprime import status
    points = [(n, round(0.5 * math.log(n) ** 3), False) for n in (10**4, 10**6, 10**9, 10**12)]
    c, a, count = status.growth_fit(points)
    assert count == 4 and abs(a - 3) < 0.02 and abs(c - 0.5) < 0.05


def test_current_file_links_a_plot_written_beside_it(tmp_path):
    from semiprime import cli
    run = manifest.Run.open(str(tmp_path / "band"), start=5, segment_width=1 << 16,
                            lookback=4_000_000)
    for index in range(2):
        lo, hi = run.segment_bounds(index)
        manifest.write_json_atomic(run.segment_path(index),
                                   engine.run_segment(lo, hi, run.lookback))
        run.record(index, "python")
    out = str(tmp_path / "CURRENT.md")
    assert cli.write_current(out, str(tmp_path / "band"), None)
    svg = tmp_path / "CURRENT-records.svg"
    assert svg.exists() and svg.read_text().startswith("<svg")
    assert "![Record delta against n](CURRENT-records.svg)" in open(out).read()
    # Nothing moved, so nothing changed: the plot carries no timestamp.
    assert not cli.write_current(out, str(tmp_path / "band"), None)


def test_square_payload_says_whether_n_still_fits_in_64_bits():
    inside = squares.scan_m_range(2, 1000)
    assert inside["n_fits_64_bit"] is True
    beyond = squares.scan_m_range(squares.M_FITS_64, squares.M_FITS_64 + 4)
    assert beyond["n_fits_64_bit"] is False
    # Python itself does not overflow, so the answers there are still right.
    m, k = beyond["records"][0]
    assert m - k > 1 and (m - k) * (m + k) == m * m - k * k


@pytest.mark.skipif(not os.path.exists(CPP_SQUARES), reason="C++ square scan not built")
def test_cpp_square_scan_refuses_a_range_that_would_overflow(tmp_path):
    out = str(tmp_path / "sq.json")
    done = subprocess.run([CPP_SQUARES, "--lo-m", "2", "--hi-m", str(2**64 - 616),
                           "--out", out], capture_output=True, text=True)
    assert done.returncode == 2
    assert "overflow" in done.stderr
    assert not os.path.exists(out)
