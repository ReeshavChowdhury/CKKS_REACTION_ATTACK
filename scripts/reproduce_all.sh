#!/usr/bin/env bash
# End-to-end reproduction script for the CKKS reaction-attack artifact.
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$ROOT_DIR"

echo "[1/4] Building Go binaries..."
go build -trimpath -o ckks-core ./src/core
go build -trimpath -o ckks-ext ./src/extensions

echo "[2/4] Running quick smoke benchmarks (1 trial each; see REPRODUCIBILITY.md for full sweeps)..."
./ckks-core -mode c2s -logn 12 -secret p:0.666667 -trials 1 -workers 4
./ckks-core -mode grouptest -logn 12 -secret h:128 -known-h=true -trials 1 -workers 4
./ckks-core -mode noc2s -logn 12 -secret h:128 -biht-c 12 -trials 1 -workers 4
./ckks-ext -attack active_biht -logn 12 -secret h:128 -c 8.0 -trials 1 -workers 4
./ckks-ext -attack evk -logn 12 -secret p:0.666667 -trials 1 -workers 4
./ckks-ext -attack threshold -logn 12 -secret p:0.666667 -parties 3 -flood 0.0001 -trials 1 -workers 4

echo "[3/4] Regenerating manuscript figures from saved logs..."
python3 scripts/generate_figures.py

echo "[4/4] Compiling manuscript/main.pdf (if xelatex is available)..."
if command -v xelatex >/dev/null 2>&1; then
  (cd manuscript && xelatex -interaction=nonstopmode main.tex >/dev/null && xelatex -interaction=nonstopmode main.tex >/dev/null && rm -f main.aux main.log main.out)
  echo "Compiled manuscript/main.pdf"
else
  echo "xelatex not found; skipping PDF compilation."
fi
echo "DONE."
