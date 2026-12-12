#!/usr/bin/env bash
# Verify the exhaustive search on this machine, then optionally keep it going.
#
#   scripts/verify-mac.sh            verify only (about 10-20 minutes)
#   scripts/verify-mac.sh 8          verify, then search on for 8 more hours
#
# What "verified" means here: this machine, from scratch, finds exactly what the
# cloud runs found up to 2^33 (same band digest, same 9 exceptions, nothing
# beyond the lookback), its two engines agree, its sieve matches the published
# semiprime counts to 10^9, and an independent referee that shares no code
# with the search confirms the exceptions and records by factoring.
#
# Safe to stop at any moment (Ctrl-C, sleep, power loss) and safe to run again:
# the search resumes from its manifest and a cut-off segment is simply redone.
# Linux works too; caffeinate is used only where it exists.

set -euo pipefail

HOURS="${1:-}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
RUN_DIR="${RUN_DIR:-$HOME/semiprime-runs/band}"   # outside the repo: this is the evidence, keep it
WIDTH=$((1 << 30))        # fixed per run directory; few enough files for a long run
LOOKBACK=16000000         # fixed per run directory; covers delta up to 4000
CHECK_TO=$((1 << 33))
EXPECTED_DIGEST="e861f3136058dcff336eaefa2e214ade0443292ee66889d29ee29087c283b844"
EXPECTED_EXCEPTIONS="[12, 17, 28, 32, 72, 108, 117, 297, 657]"   # A100570 from 5 up
SEARCH_TO=$((1 << 50))    # a ceiling the time budget reaches long before

if [[ -n "$HOURS" && ! "$HOURS" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
    echo "usage: $0 [hours to keep searching after verifying]" >&2
    exit 2
fi

# Keep the machine awake for the whole script (needs AC power on a laptop with the lid closed).
if [[ "$(uname)" == "Darwin" && -z "${UNDER_CAFFEINATE:-}" ]] && command -v caffeinate >/dev/null; then
    export UNDER_CAFFEINATE=1
    exec caffeinate -is "$0" "$@"
fi

cd "$REPO"
if [[ "$(uname)" == "Darwin" ]]; then CORES="$(sysctl -n hw.ncpu)"; else CORES="$(nproc)"; fi
WORKERS="${WORKERS:-$CORES}"
LOG_DIR="$(dirname "$RUN_DIR")/logs"
mkdir -p "$RUN_DIR" "$LOG_DIR"
LOG="$LOG_DIR/verify-$(date +%Y%m%d-%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

step() { printf '\n=== %s  [%s]\n' "$1" "$(date +%H:%M:%S)"; }
pass() { printf 'PASS  %s\n' "$1"; PASSED+=("$1"); }
fail() { printf '\nFAIL  %s\n\nNothing past this point was run. Log: %s\n' "$1" "$LOG"; exit 1; }
PASSED=()

echo "repo      $REPO"
echo "run dir   $RUN_DIR"
echo "workers   $WORKERS of $CORES cores"
echo "log       $LOG"

step "1. Tools"
command -v cmake >/dev/null || fail "cmake not found: brew install cmake"
command -v c++ >/dev/null || fail "no C++ compiler: xcode-select --install"
PY="${PYTHON:-python3}"
"$PY" -c 'import sys; sys.exit(sys.version_info < (3, 10))' \
    || fail "need Python 3.10 or newer (found $("$PY" --version 2>&1)): brew install python"
if [[ ! -x .venv/bin/python ]]; then "$PY" -m venv .venv; fi
.venv/bin/python -m pip install --quiet --upgrade pip numpy pytest
PY="$REPO/.venv/bin/python"
pass "tools: $("$PY" --version), $(cmake --version | head -1), numpy $("$PY" -c 'import numpy; print(numpy.__version__)')"

step "2. Build the C++ engine"
cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release >/dev/null
cmake --build cpp/build -j "$CORES" >/dev/null
[[ -x cpp/build/semiprime_segment && -x cpp/build/square_records ]] || fail "C++ build"
pass "C++ engine built"

step "3. Test suite, including the C++ against Python tests"
"$PY" -m pytest tests -q -rs | tee /tmp/semiprime-pytest.txt
grep -q " skipped" /tmp/semiprime-pytest.txt && fail "some tests were skipped (see above)"
pass "test suite, nothing skipped"

step "4. Both engines on the same ranges must give the same digest"
"$PY" -m semiprime compare --lo 5 --hi $((1 << 24)) || fail "engines differ on [5, 2^24)"
"$PY" -m semiprime compare --lo $((CHECK_TO - (1 << 24))) --hi $CHECK_TO \
    || fail "engines differ just below 2^33"
pass "C++ and Python agree, at the bottom of the range and just below 2^33"

step "5. Sieve against published semiprime counts (OEIS A066265), up to 10^9"
"$PY" -m semiprime published --upto 9 || fail "sieve disagrees with a published count"
pass "semiprime counts match A066265 at every power of 10 up to 10^9"

step "6. Exhaustive search from 5 to 2^33 on this machine"
"$PY" -m semiprime run --dir "$RUN_DIR" --to $CHECK_TO --width $WIDTH \
    --lookback $LOOKBACK --workers "$WORKERS" --engine cpp

step "7. Result against the cloud run"
"$PY" - "$RUN_DIR" "$CHECK_TO" "$EXPECTED_DIGEST" "$EXPECTED_EXCEPTIONS" <<'EOF' || fail "result differs from the cloud run (see above)"
import json, sys
sys.path.insert(0, ".")
from semiprime import digest, manifest
run_dir, check_to, expected, expected_exc = sys.argv[1], int(sys.argv[2]), sys.argv[3], json.loads(sys.argv[4])
run = manifest.Run.open(run_dir, start=None, segment_width=None, lookback=None)
totals = run.merge(check=True)          # re-hashes every segment file against the manifest
ok = True
def check(label, good, detail):
    global ok
    print("  %-34s %s  %s" % (label, "ok  " if good else "BAD ", detail))
    ok &= good
check("frontier", totals["frontier"] >= check_to, totals["frontier"])
in_range = [n for n in totals["exceptions"] if n < check_to]
check("exceptions below 2^33", in_range == expected_exc, in_range)
check("gave up at the lookback", not totals["deep"], len(totals["deep"]))
mine = digest.digest_of_totals(totals, hi=check_to) if totals["frontier"] == check_to else None
if mine is not None:
    check("band digest to 2^33", mine == expected, mine)
else:
    print("  band digest to 2^33                (run already past 2^33; checked on the first run)")
sys.exit(0 if ok else 1)
EOF
pass "result to 2^33 matches the cloud run: digest, the 9 exceptions, none beyond the lookback"

step "8. Recompute two finished segments from scratch"
"$PY" -m semiprime recheck --dir "$RUN_DIR" --count 2 || fail "a finished segment does not reproduce"
pass "finished segments reproduce exactly"

step "9. Independent referee (shares no code with the search; factors numbers itself)"
"$PY" tools/independent_verify.py --dir "$RUN_DIR" --exceptions --records --sample 200 \
    || fail "the referee disagrees with the search"
pass "referee confirms every exception and record, and a random sample of 200 n"

step "Verified"
printf '  %s\n' "${PASSED[@]}"
echo
echo "No n from 658 to 2^33 = $CHECK_TO is missing a delta (none is outside"
echo "a square plus a semiprime), reproduced independently on this machine."

if [[ -z "$HOURS" ]]; then
    echo
    echo "To keep searching, run again with a number of hours, e.g.  $0 8"
    exit 0
fi

step "10. Searching on for $HOURS hours (stop any time with Ctrl-C; run again to resume)"
BUDGET="$("$PY" -c "print(int(float('$HOURS') * 3600))")"
"$PY" -m semiprime run --dir "$RUN_DIR" --to $SEARCH_TO --width $WIDTH \
    --lookback $LOOKBACK --workers "$WORKERS" --engine cpp --budget "$BUDGET" \
    --current "$RUN_DIR/CURRENT.md"

step "11. The new bound"
"$PY" - "$RUN_DIR" <<'EOF'
import sys
sys.path.insert(0, ".")
from semiprime import digest, manifest, oeis
run = manifest.Run.open(sys.argv[1], start=None, segment_width=None, lookback=None)
t = run.merge(check=True)
terms = oeis.a100570_terms(t["exceptions"])
print("searched every n up to   %d  (about %.3g)" % (t["frontier"], t["frontier"]))
print("not square + semiprime   %s" % terms)
print("gave up at the lookback  %d%s" % (len(t["deep"]), "" if not t["deep"] else "  <- RUN INCOMPLETE"))
print("band digest              %s" % digest.digest_of_totals(t))
if not t["deep"]:
    print("\nNo n from %d to %d is missing a delta." % (max(terms) + 1, t["frontier"]))
EOF
"$PY" tools/independent_verify.py --dir "$RUN_DIR" --exceptions --sample 200 \
    || fail "the referee disagrees with the search"
echo
echo "Current-state file: $RUN_DIR/CURRENT.md    Log: $LOG"
