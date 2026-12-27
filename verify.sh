#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "=== PC-008940 DETERMINISTIC VERIFICATION ==="
echo "[1/6] Pure-stdlib errata ledger validation"
python3 -B src/literature_audit.py

echo "[2/6] Verify committed certified data schemas and quantitative invariants"
python3 -B src/tamper_tests.py --validate-only

echo "[3/6] Check Python bytecode and clean repo hygiene"
PYC_COUNT="$(find . -name '*.pyc' -o -name '__pycache__' | wc -l | tr -d ' ')"
echo "PYC_COUNT=${PYC_COUNT}"
test "${PYC_COUNT}" -eq 0

echo "[4/6] Check secret/token/path leak hygiene"
LEAK_HITS="$({ grep -rnE 'ghp_[A-Za-z0-9]{20}|github_pat_[A-Za-z0-9_]{20}|sk-[A-Za-z0-9]{20}|AIza[0-9A-Za-z_-]{20}|/pscratch/|/global/homes/|/global/u1/' README.md proof.md log.md manifest.json src data trace 2>/dev/null || true; } | wc -l | tr -d ' ')"
echo "LEAK_HITS=${LEAK_HITS}"
test "${LEAK_HITS}" -eq 0

echo "[5/6] Optional full C++17 rebuild check (if g++ available)"
if command -v g++ >/dev/null 2>&1; then
  TMPBIN="$(mktemp /tmp/pc8940_solver.XXXXXX)"
  TMPJSON="$(mktemp /tmp/pc8940_out.XXXXXX.json)"
  trap 'rm -f "$TMPBIN" "$TMPJSON"' EXIT
  g++ -O2 -std=c++17 -Wall -Wextra -o "$TMPBIN" src/continuum_fss_solver.cpp
  "$TMPBIN" "$TMPJSON" >/dev/null
  diff -u data/continuum_fss_results.json "$TMPJSON"
  echo "CPP_REPLAY_BYTE_IDENTICAL=OK"
else
  echo "CPP_REPLAY_SKIPPED=no_gpp"
fi

echo "[6/6] Run 24 adversarial tamper tests"
python3 -B src/tamper_tests.py

echo "=== VERIFY_STATUS=PASS ==="
