#!/bin/sh
set -eu

SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
cd "$SCRIPT_DIR"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

if [ -n "${PYTHON_BIN:-}" ]; then
  PY="$PYTHON_BIN"
elif command -v python3 >/dev/null 2>&1; then
  PY="$(command -v python3)"
else
  echo "python3 not found" >&2
  exit 1
fi

CXX="${CXX:-g++}"
"$CXX" -O3 -fopenmp -std=c++17 "$SCRIPT_DIR/verify_cert.cpp" -o "$SCRIPT_DIR/verify_cert"

exec "$PY" "$SCRIPT_DIR/verify.py"
