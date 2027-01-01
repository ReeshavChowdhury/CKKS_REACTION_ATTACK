# Beyond Optimal-Query C2S: Galois-Free, Active, and Flooding-Resilient Reaction Attacks on CKKS Deployments

Artifact and manuscript repository for reproducing all tables, figures, and experiments.

## Repository Structure
- [`manuscript/`](manuscript/) — IEEEtran LaTeX source (`main.tex`), compiled PDF (`main.pdf`), and generated plots (`figures/*.pdf`, `figures/*.png`).
- [`src/core/`](src/core/) — Entropy-guided radix `c2s` (`B=8`), hybrid `skip-k` + binary-shifted `{0,1}` Sign-LWE (`solve_lwe.py`), Hwang GBSA `grouptest`, and zero-Galois-key `noc2s` (Wiener IDFT, Douglas–Rachford, passive BIHT).
- [`src/extensions/`](src/extensions/) — Flooding-resilient `flood_biht` / `flood_c2s`, Two-Stage Active-Learning BIHT (`active_biht`), Zero-PK `evk` attack, and Threshold CKKS share recovery (`threshold`).
- [`results/`](results/) — Saved benchmark logs (`results/core/exp1_stats.txt`–`exp6_n_indep.txt` and `results/extensions/novel_bench.txt`).
- [`scripts/`](scripts/) — `generate_figures.py` (parses `results/` to regenerate all plots) and `reproduce_all.sh` (end-to-end build, smoke test, figure generation, and PDF compilation).

## Quick Reproduction
```bash
# 1. Build binaries (requires Go >= 1.24; SageMath/fpylll for solve_lwe.py; Python3 + matplotlib for plots)
go build -trimpath -o ckks-core ./src/core
go build -trimpath -o ckks-ext ./src/extensions

# 2. Run smoke test + regenerate all figures + compile manuscript/main.pdf
bash scripts/reproduce_all.sh
```
See [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md) for the exact commands corresponding to every table and figure in `manuscript/main.pdf`.
