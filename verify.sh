#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python (-O / PYTHONOPTIMIZE) with exit code 2.
if [[ -n "${PYTHONOPTIMIZE:-}" && "${PYTHONOPTIMIZE}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is refused." >&2
  exit 2
fi
if python3 -c "import sys; sys.exit(0 if __debug__ else 2)" >/dev/null 2>&1; then
  :
else
  echo "ERROR: Optimized Python (-O) is refused." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# 1. Explicitly test that -O and PYTHONOPTIMIZE=1 are refused with exit 2
set +e
python3 -O scripts/t1_nnlo_sun_algebra.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 scripts/t2_arb_twoloop_poles.py >/dev/null 2>&1
RC_OPT=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_OPT" -ne 2 ]]; then
  echo "ERROR: Optimization refusal failed (RC_O=$RC_O, RC_OPT=$RC_OPT)" >&2
  exit 1
fi
echo "PYTHONOPTIMIZE_REFUSED=True"
echo "PY_O_REFUSED=True"

# 2. Verify SHA-256 manifest
python3 scripts/build_manifest.py --verify

# 3. Replay T1 exact SymPy algebra, T2 80-dps Arb certificates, T3 dispersion+dChPT, T4 offline audit
python3 scripts/t1_nnlo_sun_algebra.py
python3 scripts/t2_arb_twoloop_poles.py
python3 scripts/t3_chiral_dispersion_and_dilaton.py
python3 scripts/t4_audit_and_forensics.py

# 4. Build and run zero-warning ISO C++17 independent cross-check
TMP_BIN="$(mktemp /tmp/pc12441_cpp_XXXXXX)"
trap 'rm -f "$TMP_BIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o "$TMP_BIN"
echo "CPP17_WERROR_BUILD_OK=True"
"$TMP_BIN"

# 5. Run 30 adversarial tamper tests
python3 tests/tamper_suite.py

# 6. Verify manifest still intact (replays must be byte-identical to committed data!)
python3 scripts/build_manifest.py --verify

# 7. Hygiene / leak / forbidden-file / balanced-math checks
python3 scripts/check_hygiene.py

echo "ALL_CHECKS_PASSED"
