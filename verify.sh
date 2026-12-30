#!/usr/bin/env bash
# Self-verification gate for PC-2029 (Intra-unit-cell magnetic order in a minimal cuprate Hubbard model).
# Runs:
#   1. Optimization-flag refusal checks (-O and PYTHONOPTIMIZE=1 must exit 2)
#   2. Theorems 1, 2, 3 (SymPy + 80-dps python-flint Arb + 2D BZ O(U^2) vertex)
#   3. ISO C++17 (-std=c++17 -O2 -Wall -Wextra -Werror) exact Lanczos ED engine
#   4. Theorem 4 (independent SciPy cross-check + Cu4O8 band check + 8A finite-T canonical trace)
#   5. Dynamic primary-source printed-PDF audit
#   6. SHA-256 manifest verification
#   7. Markdown math/header/hygiene/leak/PYC validator
#   8. 34-test adversarial tamper suite (with --skip-tamper option only for inner tests)
set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE || true

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO"

echo "[1/8] Checking optimization-flag refusal (-O and PYTHONOPTIMIZE=1 -> exit 2)..."
set +e
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_ENV=$?
set -e
if [ "$RC_O" -ne 2 ] || [ "$RC_ENV" -ne 2 ]; then
  echo "FAIL: optimization refusal codes RC_O=$RC_O RC_ENV=$RC_ENV (expected 2, 2)" >&2
  exit 1
fi
echo "  OK (RC_O=2, RC_ENV=2)"

echo "[2/8] Running Theorems 1, 2, 3..."
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py

echo "[3/8] Compiling and running zero-dependency ISO C++17 ED engine (-Werror)..."
TMPBIN="$(mktemp /tmp/pc2029_ed_XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror src/hubbard_ed_xc.cpp -o "$TMPBIN"
"$TMPBIN" data/results_t4_ed_cpp.json

echo "[4/8] Running Theorem 4 (SciPy cross-check + Cu4O8 band check + 8A finite-T trace)..."
python3 -B scripts/prove_theorem_4.py

echo "[5/8] Running dynamic primary-source audit..."
python3 -B scripts/audit_literature.py

echo "[6/8] Verifying SHA-256 manifest..."
python3 -B scripts/build_manifest.py --verify

echo "[7/8] Running markdown math, hygiene, PYC, and leak checks..."
python3 -B scripts/validate_md.py

echo "[8/8] Running 34-test adversarial tamper suite..."
python3 -B scripts/run_tamper_tests.py

echo "VERIFY_SH PASS (PC-2029)"
