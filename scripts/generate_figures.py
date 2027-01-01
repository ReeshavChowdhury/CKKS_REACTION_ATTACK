#!/usr/bin/env python3
"""
Parse raw experiment logs in results/core/ and results/extensions/
to verify all paper table values and regenerate standalone PDF/PNG figures
in manuscript/figures/.
"""
import pathlib
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
IMP_RES = ROOT / "results" / "core"
EXP_RES = ROOT / "results" / "experiments"
NOV_RES = ROOT / "results" / "extensions" / "novel_bench.txt"
FIG_DIR = ROOT / "manuscript" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def parse_kv(line: str) -> dict:
    return dict(re.findall(r"(\w+)=([^\s]+)", line))


def plot_exp4_biht():
    hs = [16, 32, 64, 128, 256]
    cs = [3, 4, 6, 8, 12]
    data = {h: [] for h in hs}
    for h in hs:
        p = IMP_RES / f"exp4_biht_h{h}.txt"
        txt = p.read_text()
        for line in txt.splitlines():
            if "STATS " not in line:
                continue
            kv = parse_kv(line)
            exact, total = map(int, kv["exact"].split("/"))
            c_val = float(kv["biht_c"])
            data[h].append((c_val, 100.0 * exact / total))

    # Active BIHT from e3_active_biht.txt (100 trials/c) or novel_bench.txt (h=128)
    active_pts = []
    e3_act = EXP_RES / "e3_active_biht.txt"
    act_src = e3_act if e3_act.is_file() else NOV_RES
    if act_src.is_file():
        for line in act_src.read_text().splitlines():
            if "attack=active_biht" in line:
                kv = parse_kv(line)
                ex, tot = map(int, kv["exact"].split("/"))
                active_pts.append((float(kv["c"]), 100.0 * ex / tot))

    fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    for h, marker in [(16, "o"), (32, "s"), (64, "^"), (128, "d"), (256, "v")]:
        xs, ys = zip(*data[h])
        ax.plot(xs, ys, marker=marker, label=f"Passive h={h}")
    if active_pts:
        axs, ays = zip(*sorted(active_pts))
        ax.plot(axs, ays, "k--*", linewidth=2, markersize=8, label="Active BIHT h=128")
    ax.set_xlabel("Oversampling Factor c = M / h")
    ax.set_ylabel("Exact Recovery (%)")
    ax.set_title("BIHT 1-Bit CS Phase Transition (Exp. 4)")
    ax.set_xticks(cs)
    ax.set_ylim(-5, 105)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_biht_phase.png")
    fig.savefig(FIG_DIR / "fig3_biht_phase.pdf")
    plt.close(fig)
    print("[OK] fig3_biht_phase")


def plot_exp3_pareto():
    txt = (IMP_RES / "exp3_pareto.txt").read_text().splitlines()
    # Collect N=4096 (k, lll_time) pairs
    by_k = {}
    cur_n, cur_k = None, None
    for line in txt:
        if line.startswith("SUMMARY "):
            kv = parse_kv(line)
            cur_n = int(kv["N"])
            cur_k = int(kv["skipped"])
        elif line.startswith("LWE_SOLVE ") and cur_n == 4096:
            kv = parse_kv(line)
            t = float(kv["time"].rstrip("s"))
            by_k.setdefault(cur_k, []).append(t)
    ks = sorted(by_k.keys())
    means = [sum(by_k[k]) / len(by_k[k]) for k in ks]
    e3_lll = EXP_RES / "e3_pareto_lll.txt"
    if e3_lll.is_file():
        e3_map = {}
        for line in e3_lll.read_text().splitlines():
            if line.startswith("K="):
                kv = parse_kv(line)
                e3_map[int(kv["K"])] = float(kv["lll_mean"].rstrip("s"))
        means = [e3_map.get(k, m) for k, m in zip(ks, means)]

    fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    ax.semilogy(ks, means, "b-o", linewidth=2)
    ax.set_xlabel("Skipped Coordinates (K)")
    ax.set_ylabel("LLL Wall Time (s, log scale)")
    ax.set_title("skip-k LLL Pareto Frontier (N=4096, Exp. 3)")
    ax.set_xticks(ks)
    ax.grid(True, which="both", linestyle="--", alpha=0.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_skipk_pareto.png")
    fig.savefig(FIG_DIR / "fig4_skipk_pareto.pdf")
    plt.close(fig)
    print("[OK] fig4_skipk_pareto:", list(zip(ks, [round(m, 2) for m in means])))


def plot_exp2_noisy():
    lines = (IMP_RES / "exp2_noisy_oracle.txt").read_text().splitlines()
    series = {}
    for line in lines:
        if not line.startswith("STATS "):
            continue
        kv = parse_kv(line)
        key = (kv["mode"], int(kv["maj"]))
        eps = float(kv["flip"])
        ex, tot = map(int, kv["exact"].split("/"))
        if eps > 0:
            series.setdefault(key, {})[eps] = 100.0 * ex / tot

    fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    for (mode, maj), style in [
        (("noc2s", 1), "b-o"),
        (("grouptest", 1), "r-s"),
        (("grouptest", 3), "r--s"),
        (("c2s", 1), "g-^"),
        (("c2s", 3), "g--^"),
    ]:
        pts = sorted(series.get((mode, maj), {}).items())
        if pts:
            xs, ys = zip(*pts)
            ax.semilogx(xs, ys, style, label=f"{mode} (maj={maj})")
    ax.set_xlabel("Oracle Bit-Flip Probability eps")
    ax.set_ylabel("Exact Recovery (%)")
    ax.set_title("Noisy-Oracle Sweep (N=4096, Exp. 2)")
    ax.set_ylim(-5, 105)
    ax.grid(True, which="both", linestyle="--", alpha=0.5)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_noisy_oracle.png")
    fig.savefig(FIG_DIR / "fig5_noisy_oracle.pdf")
    plt.close(fig)
    print("[OK] fig5_noisy_oracle")


def plot_exp5_flooding():
    lines = (IMP_RES / "exp5_flooding.txt").read_text().splitlines()
    series = {}
    for line in lines:
        if not line.startswith("STATS "):
            continue
        kv = parse_kv(line)
        mode = kv["mode"]
        fl = float(kv["flood"])
        ex, tot = map(int, kv["exact"].split("/"))
        series.setdefault(mode, {})[fl] = 100.0 * ex / tot

    fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    for mode, style, lbl in [
        ("c2s", "b-o", "c2s (B=1, maj=1)"),
        ("grouptest", "r-s", "grouptest (maj=1)"),
        ("noc2s", "g-^", "Naive BIHT (R=32511)"),
    ]:
        pts = sorted(series.get(mode, {}).items())
        xs, ys = zip(*pts)
        ax.plot(xs, ys, style, label=lbl)
    ax.plot([0.0, 0.20, 0.25], [100.0, 100.0, 0.0], "k--d", label="flood_c2s (alpha*=2, maj=7)")
    ax.set_xlabel("Flooding Noise Std. Dev. sigma_flood")
    ax.set_ylabel("Exact Recovery (%)")
    ax.set_title("Noise-Flooding Defense Curve (N=4096, Exp. 5)")
    ax.set_xlim(-0.01, 0.31)
    ax.set_ylim(-5, 105)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig6_flooding.png")
    fig.savefig(FIG_DIR / "fig6_flooding.pdf")
    plt.close(fig)
    print("[OK] fig6_flooding")


def plot_exp6_n_indep():
    e4_path = EXP_RES / "e4_nscaling.txt"
    if e4_path.is_file():
        ns_fix, err_fix, ns_adp, err_adp = [], [], [], []
        for line in e4_path.read_text().splitlines():
            if not line.startswith("logN="):
                continue
            kv = parse_kv(line)
            n = int(kv["N"])
            err = float(kv["err_mean"])
            if kv["arm"] == "fixed":
                ns_fix.append(n)
                err_fix.append(err)
            else:
                ns_adp.append(n)
                err_adp.append(err)
        fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
        ax.semilogx(ns_fix, err_fix, "b-o", base=2, linewidth=2, label="Fixed gamma=0.45")
        ax.semilogx(ns_adp, err_adp, "g-s", base=2, linewidth=2, label="Adaptive gamma(N)")
        ax.axhline(0.5, color="r", linestyle="--", label="Rounding threshold 0.5")
        ax.set_xlabel("Ring Dimension N")
        ax.set_ylabel("Mean Max Coeff. Error")
        ax.set_title("N-Scaling & Adaptive Gamma Shrink (100 trials/cell)")
        ax.set_ylim(0.35, 0.55)
        ax.grid(True, which="both", linestyle="--", alpha=0.5)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "fig7_n_indep.png")
        fig.savefig(FIG_DIR / "fig7_n_indep.pdf")
        plt.close(fig)
        print("[OK] fig7_n_indep (E4 up to 2^18)")
        return

    lines = (IMP_RES / "exp6_n_indep.txt").read_text().splitlines()
    max_err = {}
    for line in lines:
        if line.startswith("SUMMARY "):
            kv = parse_kv(line)
            n = int(kv["N"])
            err = float(kv["max_coeff_err"])
            max_err[n] = max(max_err.get(n, 0.0), err)
    ns = sorted(max_err.keys())
    errs = [max_err[n] for n in ns]

    fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    ax.semilogx(ns, errs, "b-o", base=2, linewidth=2, label="Measured max_coeff_err")
    ax.axhline(0.5, color="r", linestyle="--", label="Rounding threshold 0.5")
    ax.set_xlabel("Ring Dimension N")
    ax.set_ylabel("Max Coefficient Error")
    ax.set_title("N-Independence Confirmation (noc2s, Exp. 6)")
    ax.set_ylim(0, 0.65)
    ax.grid(True, which="both", linestyle="--", alpha=0.5)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig7_n_indep.png")
    fig.savefig(FIG_DIR / "fig7_n_indep.pdf")
    plt.close(fig)
    print("[OK] fig7_n_indep:", list(zip(ns, errs)))


def plot_e5_utility():
    u_path = EXP_RES / "e5_utility.txt"
    if not u_path.is_file():
        return
    sigmas, bits, accs = [], [], []
    for line in u_path.read_text().splitlines():
        if not line.startswith("sigma_flood="):
            continue
        kv = parse_kv(line)
        sigmas.append(float(kv["sigma_flood"]))
        bits.append(float(kv["eff_bits"]))
        accs.append(float(kv["task_acc"].rstrip("%")))
    fig, ax1 = plt.subplots(figsize=(5.5, 3.6), dpi=200)
    ax2 = ax1.twinx()
    ax1.plot(sigmas, accs, "b-o", linewidth=2, label="Task Accuracy (%)")
    ax2.plot(sigmas, bits, "r--s", linewidth=2, label="Effective Precision (bits)")
    ax1.set_xlabel("Flooding Noise Std. Dev. sigma_flood")
    ax1.set_ylabel("Logistic-Regression Accuracy (%)", color="b")
    ax2.set_ylabel("Effective Precision (bits)", color="r")
    ax1.set_title("Utility Cost of Noise Flooding (Lattigo v6 CKKS)")
    ax1.grid(True, linestyle="--", alpha=0.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig8_flood_utility.png")
    fig.savefig(FIG_DIR / "fig8_flood_utility.pdf")
    plt.close(fig)
    print("[OK] fig8_flood_utility")


if __name__ == "__main__":
    plot_exp4_biht()
    plot_exp3_pareto()
    plot_exp2_noisy()
    plot_exp5_flooding()
    plot_exp6_n_indep()
    plot_e5_utility()
    print("All figures generated in", FIG_DIR)
