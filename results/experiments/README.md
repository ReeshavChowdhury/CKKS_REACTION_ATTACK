# Experimental Validation: Theory and Results (E1–E6)

This document summarizes the mathematical formulations and complete measured results for Experiments E1–E6 in `results/experiments/`. All runs use Lattigo v6, ternary secrets, and reaction threshold $\tau = 1$.

---

## E1 — Kannan Speedup Ablation (`e1_ablation.txt`)

### Theory
In hybrid `skip-k` recovery, $K$ unqueried coordinates satisfy the linear RLWE relation $A_S s_S + \tilde{b} \equiv e_{\mathrm{pk}} \pmod{Q}$. Substituting $s_S = 2u_S - \mathbf{1}_S$ with $u_S \in \{0,1\}^K$ gives:
$$2A_S u_S + (\tilde{b} - A_S \mathbf{1}_S) \equiv e_{\mathrm{pk}} \pmod{Q},$$
which preserves the Kannan lattice determinant $Q^m w_u^{K+1}$ while halving $\mathbb{E}[\|u_S\|_2^2] = K/2$. Crucially, selecting a larger $50$-bit CRT limb ($q_1$ instead of $45$-bit $q_0$) allows fewer RLWE equations $m$ to satisfy the uniqueness/Gaussian-heuristic threshold, shrinking the Kannan lattice dimension from $d = 2K + 1$ down to $d = K + m + 1$.

### Measured Results ($N = 16{,}384$, 20 trials/arm, Sign-LWE)
| Arm | Configuration | Exact | Dim $d$ | Target Norm | Per-Instance Time ($\mu \pm \sigma$) | Amortized |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| 1 ($K=128$) | Baseline Kannan ($q_0=45\mathrm{b}$, unshifted, $m=K$, 1-core) | 20/20 | 257 | 48.1 | $1{,}607.72 \pm 56.21\,\mathrm{s}$ | $86.51\,\mathrm{s}$ |
| 2 ($K=128$) | + Binary-shifted $\{0,1\}$ ($\|u\|_2^2 \approx K/2$, 1-core) | 20/20 | 257 | 46.9 | $1{,}624.51 \pm 22.40\,\mathrm{s}$ | $83.10\,\mathrm{s}$ |
| 3 ($K=128$) | + Larger-limb $50\mathrm{b}$ $q_1$ ($m=K$, 1-core) | 20/20 | 257 | 46.9 | $1{,}882.86 \pm 48.24\,\mathrm{s}$ | $98.25\,\mathrm{s}$ |
| 4 ($K=128$) | + Dimension reduction ($d = K+m+1 = 169$, 1-core) | 20/20 | **169** | **37.5** | **$4.96 \pm 4.18\,\mathrm{s}$** | $0.85\,\mathrm{s}$ |
| 5 ($K=128$) | + Parallel batch reduction ($20$ cores) | 20/20 | 169 | 37.5 | **$4.70 \pm 4.07\,\mathrm{s}$** | **$0.83\,\mathrm{s}$** |
| 4 ($K=192$) | Dimension reduction ($d = K+m+1 = 224$, 1-core) | 20/20 | 224 | 42.5 | $88.68 \pm 3.39\,\mathrm{s}$ | $5.00\,\mathrm{s}$ |
| 5 ($K=192$) | Parallel batch reduction ($20$ cores) | 20/20 | 224 | 42.5 | $90.20 \pm 3.40\,\mathrm{s}$ | $5.08\,\mathrm{s}$ |

**Finding:** Dimension reduction ($d = 257 \to 169$) enabled by the $50$-bit $q_1$ limb accounts for the dominant **$324\times$ speedup** ($1{,}607.72\,\mathrm{s} \to 4.96\,\mathrm{s}$).

---

## E2 — Lattice Success Envelope & BKZ-Fallback Rate (`e2_envelope.txt`)

### Theory
For a $d$-dimensional Kannan lattice of determinant $\det(B) = Q^m w_u^{K+1}$, the Gaussian heuristic predicts shortest vector norm $\lambda_1 \approx \sqrt{\frac{d}{2\pi e}} \det(B)^{1/d}$. LLL ($\delta=0.95$) succeeds when the achieved root-Hermite factor $\delta_0 = (\|b_0\|_2 / \det(B)^{1/d})^{1/d}$ keeps the gap between the planted secret vector and spurious lattice vectors clear; otherwise, BKZ-$\beta$ ($\beta \in \{20,30,40,50\}$) provides progressively stronger basis reduction.

### Measured Results ($N = 16{,}384$, $p = 2/3$, 100 trials/$K$)
| $K$ | Dim $d$ | Limbs | LLL Exact | BKZ-20..50 Fallback | Wall Time ($\mu \pm \sigma$) | Observed $\delta_0$ (`rhf_lll`) | $\log_2 \delta_0$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 64 | 80 | 1 | 100/100 | 0/100 | $0.17 \pm 0.00\,\mathrm{s}$ | 0.94812 | -0.07685 |
| 128 | 169 | 1 | 100/100 | 0/100 | $4.68 \pm 5.49\,\mathrm{s}$ | 0.96784 | -0.04716 |
| 192 | 224 | 2 | 100/100 | 0/100 | $88.86 \pm 3.55\,\mathrm{s}$ | 0.96965 | -0.04446 |
| 256 | 307 | 2 | 100/100 | 0/100 | $428.28 \pm 11.43\,\mathrm{s}$ | 0.97298 | -0.03951 |
| 320 | 366 | 3 | 100/100 | 0/100 | $1{,}027.41 \pm 79.62\,\mathrm{s}$ | 0.97339 | -0.03891 |

**Finding:** Across all $500$ trials ($K \in \{64, 128, 192, 256, 320\}$), LLL ($\delta=0.95$) alone achieves $100/100$ exact recovery with $0\%$ BKZ fallback required, because the planted Kannan vector sits well below the Gaussian heuristic ($\delta_0 \le 0.9734 < 1 < 1.0219$). Thus, the practical operating envelope is governed by LLL wall time across CRT limb transitions ($1 \to 2 \to 3$).

---

## E3 — Full 100-Trial Statistics (`e3_active_biht.txt`, `e3_pareto_queries.txt`, `e3_pareto_lll.txt`)

### Measured Results ($N = 4096$, 100 trials/cell)
- **Active BIHT ($h=128$, 0 Galois keys):**
  - $c = 6.0$ ($1{,}536$ queries): **9/100** exact ($1.7183 \pm 0.1810\,\mathrm{s}$)
  - $c = 7.0$ ($1{,}792$ queries): **91/100** exact ($2.4195 \pm 0.6795\,\mathrm{s}$)
  - $c = 8.0$ ($2{,}048$ queries $= 0.500N$): **100/100** exact ($2.9285 \pm 0.7638\,\mathrm{s}$)
- **Large-$K$ `skip-k` Pareto ($p=2/3$):**
  - $K = 192$ (`m=31, dim=224, limbs=2`): **100/100** exact, $6{,}223.92 \pm 9.82$ queries, LLL $88.87 \pm 2.98\,\mathrm{s}$
  - $K = 224$ (`m=40, dim=265, limbs=2`): **100/100** exact, $6{,}172.05 \pm 9.67$ queries, LLL $212.47 \pm 4.41\,\mathrm{s}$
  - $K = 256$ (`m=50, dim=307, limbs=2`): **100/100** exact, $6{,}119.86 \pm 7.70$ queries, LLL $425.11 \pm 10.19\,\mathrm{s}$

---

## E4 — $N$-Scaling & Adaptive $\gamma$-Shrink (`e4_nscaling.txt`)

### Theory
Although per-coordinate estimation variance $\mathrm{Var}(\eta_j) = p \frac{\gamma^2/12}{1+\gamma^2/12}$ is independent of $N$ (Theorem `thm:n_indep`), the maximum error over $N$ coordinates scales as $\Theta(\sqrt{\ln N} \cdot \mathrm{std}(\eta_j))$ by extreme-value theory. Consequently, fixed $\gamma = 0.45$ eventually approaches the rounding boundary $0.5$ at $N \ge 2^{17}$. Setting $\gamma(N) = 0.45\sqrt{\ln 4096 / \ln N}$ cancels the $\sqrt{\ln N}$ tail factor, keeping $\max_j |\eta_j| < 0.5$ at $N = 2^{18}$ for $O(N \log\log N)$ total queries.

### Measured Results ($p = 2/3$, 100 trials/cell)
| $\log_2 N$ | $N$ | Fixed ($\gamma=0.45$) Exact | Fixed `err_mean` | Fixed $Q/N$ | Adaptive $\gamma(N)$ | Adaptive Exact | Adaptive `err_mean` | Adaptive $Q/N$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 12 | 4,096 | 100/100 | 0.4024 | 3.349 | 0.4500 | **100/100** | 0.3967 | 3.349 |
| 13 | 8,192 | 99/100 | 0.4220 | 3.349 | 0.4323 | **99/100** | 0.4035 | 3.407 |
| 14 | 16,384 | 97/100 | 0.4324 | 3.349 | 0.4166 | **100/100** | 0.3985 | 3.460 |
| 15 | 32,768 | 91/100 | 0.4513 | 3.349 | 0.4025 | **98/100** | 0.4076 | 3.510 |
| 16 | 65,536 | 89/100 | 0.4654 | 3.349 | 0.3897 | **99/100** | 0.4042 | 3.557 |
| 17 | 131,072 | 81/100 | 0.4815 | 3.349 | 0.3781 | **100/100** | 0.4012 | 3.600 |
| 18 | 262,144 | 68/100 | 0.4973 | 3.349 | 0.3674 | **100/100** | 0.4045 | 3.642 |

---

## E5 — Noise Flooding $N$-Dependence & Client Utility Cost (`e5_attack_n.txt`, `e5_utility.txt`)

### Theory
Adding Gaussian flooding noise $e_{\mathrm{flood}} \sim \mathcal{N}(0, \sigma_{\mathrm{flood}}^2)$ across $N/2$ complex slots gives a per-query false-oracle probability $P_{\mathrm{fo}} = 1 - \Pr[\chi_2^2 \le \tau^2/\sigma_{\mathrm{flood}}^2]^{N/2-1}$ that grows with $N$. However, $\sigma_{\mathrm{flood}}$ directly degrades honest client decryption accuracy.

### Measured Results (`flood_c2s` 100 trials/cell + Lattigo v6 Logistic Regression on 2,048 samples)
| $\sigma_{\mathrm{flood}}$ | $N=4096$ (`maj=7`) | $N=8192$ (`maj=7`) | $N=16384$ (`maj=11`) | $N=32768$ (`maj=11`) | Max $L_\infty$ Err | RMSE | Eff. Bits | Task Acc. |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | 100/100 | 100/100 | 100/100 | 100/100 | 0.0391 | 0.02674 | 5.22 | 100.00% |
| 0.05 | 100/100 | 100/100 | 100/100 | 100/100 | 0.2272 | 0.05761 | 4.12 | 90.43% |
| 0.10 | 100/100 | 100/100 | 100/100 | 100/100 | 0.3679 | 0.10182 | 3.30 | 83.25% |
| 0.15 | 100/100 | 100/100 | 100/100 | 100/100 | 0.5451 | 0.15611 | 2.68 | 77.44% |
| 0.20 | **100/100** | **98/100** | **100/100** | 42/100 | 0.6783 | 0.20738 | **2.27** | **71.97%** |
| 0.25 | 0/100 | 0/100 | 0/100 | 0/100 | 0.9359 | 0.25972 | **1.94** | **68.75%** |

---

## E6 — Head-to-Head Baseline Comparison (`e6_head2head.txt`)

| Regime | Method | Galois Keys | Exact | Queries ($\mu \pm \sigma$) | Wall Time ($\mu \pm \sigma$) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Dense $N=4096, p=2/3$ | Bian et al. ($B=1$) | $\mathrm{C2S}$ | 10/10 | $6{,}825.60 \pm 34.71$ | $37.69 \pm 5.34\,\mathrm{s}$ |
| Dense $N=4096, p=2/3$ | Ours `c2s` ($B=8$) | $\mathrm{C2S}$ | **20/20** | **$6{,}525.00 \pm 8.05$** | $4.66 \pm 0.07\,\mathrm{s}$ |
| Dense $N=4096, p=2/3$ | Ours `noc2s` ($\gamma=0.45$) | **0 (None)** | 20/20 | $13{,}346.65 \pm 41.33$ | $9.83 \pm 0.08\,\mathrm{s}$ |
| Sparse $N=4096, h=128$ | Bian et al. (`gt`) | $\mathrm{C2S}$ | 10/10 | $1{,}060.90 \pm 17.91$ | $4.76 \pm 0.11\,\mathrm{s}$ |
| Sparse $N=4096, h=128$ | Ours `grouptest` (GBSA) | $\mathrm{C2S}$ | **20/20** | **$827.00 \pm 5.17$** | $3.18 \pm 0.02\,\mathrm{s}$ |
| Sparse $N=4096, h=128$ | Ours `noc2s` BIHT ($c=12$) | **0 (None)** | 20/20 | $3{,}072.00 \pm 0.00$ | $2.64 \pm 0.05\,\mathrm{s}$ |
| Sparse $N=4096, h=128$ | Ours `active_biht` ($c=8$) | **0 (None)** | **20/20** | **$2{,}048.00 \pm 0.00$** | $1.92 \pm 0.04\,\mathrm{s}$ |
| Sparse $N=16384, h=128$ | Bian et al. (`gt`) | $\mathrm{C2S}$ | 3/3 | $1{,}436.33 \pm 29.77$ | $25.47 \pm 0.64\,\mathrm{s}$ |
| Sparse $N=16384, h=128$ | Ours `grouptest` (GBSA) | $\mathrm{C2S}$ | **10/10** | **$1{,}086.70 \pm 6.78$** | $17.44 \pm 0.19\,\mathrm{s}$ |
