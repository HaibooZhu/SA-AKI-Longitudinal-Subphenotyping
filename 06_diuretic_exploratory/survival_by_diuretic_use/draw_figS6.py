"""Figure S6 (R2): ICU survival by diuretic use (unadjusted), MIMIC-IV and AUMC, in the R1 Figure S6 layout,
from the released C4 aggregates (panels s6|mimic, s6|aumc; arm 1 = diuretic use, 0 = no diuretic use)."""
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import pandas as pd
from matplotlib import pyplot as plt

E = Path(os.environ["SAKI_OUTCOMES_DIR"]) / "aggregate"
km = pd.read_csv(E / "C4_km_curves.csv")
st = pd.read_csv(E / "C4_km_stats.csv")
ARMS = [("0", "No diuretic use group", "#F8766D"), ("1", "Diuretic use group", "#619CFF")]


def p_text(p):
    return "p < 0.0001" if p < 1e-4 else f"p = {p:.2g}"


def main():
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.85))
    for ax, (co, name, letter) in zip(axes, [("mimic", "MIMIC-IV", "A"), ("aumc", "AUMC", "B")]):
        pn = f"s6|{co}"
        for arm, lab, col in ARMS:
            d = km[(km.panel == pn) & (km.arm.astype(str) == arm) & km.surv.notna()].sort_values("time")
            ax.step(d.time, d.surv, where="post", color=col, lw=1.4, label=lab)
            ax.fill_between(d.time, d.lower, d.upper, step="post", color=col, alpha=0.25, lw=0)
        ax.text(1, 0.18, p_text(st.loc[st.panel == pn, "logrank_p"].iloc[0]), fontsize=13)
        ax.set_xlim(-1.5, 31.5)
        ax.set_ylim(-0.03, 1.05)
        ax.set_xticks([0, 10, 20, 30])
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0], ["0.00", "0.25", "0.50", "0.75", "1.00"])
        ax.tick_params(labelsize=11)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel("Follow up time (days)", fontsize=13)
        ax.set_ylabel("ICU survival probability", fontsize=13)
        ax.set_title(name, fontsize=12, loc="left", pad=22)
        ax.legend(loc="lower left", bbox_to_anchor=(0.05, 1.0), ncol=2, fontsize=7.2, frameon=False,
                  handlelength=1.0, columnspacing=0.4)
        ax.text(-0.2, 1.17, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")
    fig.tight_layout()
    out = E / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "FigureS6_ICU_survival_diuretic_use.png", dpi=300)
    fig.savefig(out / "FigureS6_ICU_survival_diuretic_use.pdf")


if __name__ == "__main__":
    main()
