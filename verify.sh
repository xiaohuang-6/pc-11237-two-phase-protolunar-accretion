#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Refuse PYTHONOPTIMIZE mode
if [ "${PYTHONOPTIMIZE:-0}" != "0" ] && [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: PYTHONOPTIMIZE is refused by verify.sh" >&2
  exit 1
fi

echo "=== PC-11237 VERIFICATION ==="
echo "[1/9] Manifest SHA-256 & forbidden-file check"
python3 -B src/build_manifest.py --verify

echo "[2/9] Compile zero-dependency ISO C++17 two-phase disk solver (-Werror)"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/disk_solver.cpp -o src/disk_solver
echo "CPP17_COMPILE_OK"

echo "[3/9] Replay C++17 disk solver & assert byte-identical output"
TMP_CPP="$(mktemp)"
trap 'rm -f "$TMP_CPP"' EXIT
./src/disk_solver "$TMP_CPP"
cmp -s "$TMP_CPP" data/disk_solver_results.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"

echo "[4/9] Theorem 1 (conservation bounds, Appendix A, GT Laplace coeffs)"
python3 -B src/prove_theorem_1.py --verify

echo "[5/9] Theorem 2 (two-phase thermodynamics, stratified attractor)"
python3 -B src/prove_theorem_2.py --verify

echo "[6/9] Theorem 3 (Lynden-Bell & Pringle PDE, Martingale, Bessel J_+-1/4)"
python3 -B src/prove_theorem_3.py --verify

echo "[7/9] Theorem 4 (gas-drag inspiral barrier, Nakajima+24 checks)"
python3 -B src/prove_theorem_4.py --verify

echo "[8/9] Theorem 5 + legacy audit + primary-source audit"
python3 -B src/prove_theorem_5.py --verify
python3 -B src/audit_legacy.py --verify
python3 -B src/audit_primary_sources.py --verify

echo "[9/9] 26-test adversarial tamper & refusal suite"
python3 -B src/tamper_suite.py --verify

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0
echo "VERIFY_ALL_PASS=YES"
