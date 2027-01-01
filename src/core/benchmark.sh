#!/usr/bin/env bash
# Head-to-head benchmark comparing baseline vs improved CKKS reaction attacks.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
OUT_DIR=${OUT_DIR:-"$ROOT/improved/bench_runs"}
BIN=${BIN:-"$OUT_DIR/improved"}
BASE_BIN=${BASE_BIN:-"$OUT_DIR/baseline-attack"}
BASE_GT_BIN=${BASE_GT_BIN:-"$OUT_DIR/baseline-grouptest"}
PYTHON_SAGE=${PYTHON_SAGE:-"python3"}

mkdir -p "$OUT_DIR"
(cd "$ROOT" && go build -trimpath -o "$BIN" ./improved)
(cd "$ROOT" && go build -trimpath -o "$BASE_BIN" .)
(cd "$ROOT" && go build -trimpath -o "$BASE_GT_BIN" ./grouptest)

echo "=== 1. C2S Dense / Skewed Ternary & Gaussian (N=4096) ==="
for spec in "p:0.666667" "p:0.9" "p:0.333333" "p:0.5" "g:3.2"; do
  "$BIN" -mode c2s -logn 12 -logq0 35 -logd 30 -secret "$spec" | grep '^SUMMARY '
done

echo "=== 2. Hybrid Sub-Entropy Dense Ternary (N=4096, skip-k=128) ==="
"$BIN" -mode c2s -logn 12 -logq0 35 -logd 30 -secret p:0.666667 -skip-k 128 -export "$OUT_DIR/lwe_dense_k128.txt" | grep -E '^(SUMMARY|LWE_EXPORT) '
$PYTHON_SAGE "$ROOT/improved/solve_lwe.py" "$OUT_DIR/lwe_dense_k128.txt"

echo "=== 3. Unified Hwang GBSA + Multi-Limb Sign-LWE ==="
for case in "12:35:30:32" "12:35:30:64" "12:35:30:128" "14:45:40:128" "16:55:50:128"; do
  IFS=: read -r ln lq ld h <<< "$case"
  exp="$OUT_DIR/lwe_gt_ln${ln}_h${h}.txt"
  "$BIN" -mode grouptest -logn "$ln" -logq0 "$lq" -logd "$ld" -secret "h:$h" -known-h=true -export "$exp" | grep -E '^(IMPROVED_GROUPTEST|SUMMARY|LWE_EXPORT) '
  $PYTHON_SAGE "$ROOT/improved/solve_lwe.py" "$exp"
done

echo "=== 4. No-C2S Direct Fourier Attack (ZERO Galois Keys, Level-1 Leveled CKKS) ==="
"$BIN" -mode noc2s -logn 12 -logq0 35 -logd 30 -secret p:0.666667 -noc2s-w 0.45 | grep -E '^(NOC2S_INFO|SUMMARY) '
"$BIN" -mode noc2s -logn 14 -logq0 45 -logd 40 -secret p:0.666667 -noc2s-w 0.35 | grep -E '^(NOC2S_INFO|SUMMARY) '
