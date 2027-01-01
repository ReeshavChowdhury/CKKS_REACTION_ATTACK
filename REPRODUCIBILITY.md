# Reproducibility Guide

## Prerequisites
- **Go:** 1.24+ (`Lattigo v6.2.0` via `go.mod` / `go.sum`)
- **Python 3:** `matplotlib` (for `scripts/generate_figures.py`)
- **SageMath / `fpylll`:** Required only for hybrid `skip-k` LLL solving (`src/core/solve_lwe.py`)
- **TeX Live (`xelatex`):** Required only to recompile `manuscript/main.tex` (`IEEEtran`, `tikz`, `pgfplots`, `algorithm2e`)

## Reproducing Manuscript Tables & Figures

### 1. Regenerate All Figures from Saved Logs
```bash
python3 scripts/generate_figures.py
```
Outputs `manuscript/figures/fig3_biht_phase.{png,pdf}`, `fig4_skipk_pareto.{png,pdf}`, `fig5_noisy_oracle.{png,pdf}`, `fig6_flooding.{png,pdf}`, `fig7_n_indep.{png,pdf}`, and `fig8_flood_utility.{png,pdf}`. See [results/experiments/README.md](results/experiments/README.md) for the complete E1–E6 theory and measured results summary.

### 2. Table III — Multi-Trial Statistics (Experiment 1)
```bash
./ckks-core -mode c2s -logn 12 -logq0 35 -logd 30 -secret p:0.666667 -trials 100 -workers 14
./ckks-core -mode c2s -logn 12 -logq0 35 -logd 30 -secret g:3.2 -trials 20 -workers 14
./ckks-core -mode grouptest -logn 16 -logq0 55 -logd 50 -secret h:128 -known-h=true -trials 10 -workers 28
./ckks-core -mode noc2s -logn 12 -logq0 35 -logd 30 -secret h:128 -biht-c 12 -trials 100 -workers 8
```

### 3. Table IV & Fig. 3 — BIHT Phase Transition & Active BIHT (Experiment 4)
```bash
for h in 16 32 64 128 256; do
  for c in 3 4 6 8 12; do
    ./ckks-core -mode noc2s -logn 12 -logq0 35 -logd 30 -secret "h:$h" -biht-c "$c" -trials 100 -workers 14
  done
done
./ckks-ext -attack active_biht -logn 12 -secret h:128 -c 8.0 -trials 20 -workers 14
```

### 4. Table V & Fig. 4 — `skip-k` Pareto Frontier (Experiment 3)
```bash
for k in 64 96 128 160 192 224 256; do
  ./ckks-core -mode c2s -logn 12 -logq0 35 -logd 30 -secret p:0.666667 -skip-k "$k" -lwe-out "lwe_k${k}.txt" -trials 1
  sage -python src/core/solve_lwe.py "lwe_k${k}.txt"
done
```

### 5. Tables VI–VII & Figs. 5–6 — Noisy Oracle & Noise Flooding (Experiments 2 & 5)
```bash
./ckks-core -mode noc2s -logn 12 -secret h:128 -biht-c 10 -oracle-flip 0.001 -majority 1 -trials 20
./ckks-core -mode c2s -logn 12 -secret p:0.666667 -oracle-flip 0.001 -majority 3 -trials 20
./ckks-ext -attack flood_biht -logn 12 -secret h:128 -c 10.0 -flood 0.01 -maj 3 -trials 10
./ckks-ext -attack flood_c2s -logn 12 -secret p:0.666667 -flood 0.20 -maj 7 -trials 10
```

### 6. Tables VIII–IX & Fig. 7 — N-Independence, Zero-PK `evk`, and Threshold CKKS (Experiment 6)
```bash
./ckks-core -mode noc2s -logn 14 -logq0 45 -logd 40 -secret p:0.666667 -noc2s-w 0.45 -trials 3
./ckks-ext -attack evk -logn 12 -secret p:0.666667 -trials 20
./ckks-ext -attack threshold -logn 12 -secret p:0.666667 -parties 3 -flood 0.0001 -trials 10
```
