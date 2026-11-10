"""R2 Figure 5 (R1 layout): pairwise ROC curves of the first-24-hour research classifier retrained with the
reconstructed eICU assignments. A internal test set (MIMIC-IV + eICU, n = 1,227); B external AUMC test set
(n = 2,183). Inputs are released aggregates only (ROC on a 201-point FPR grid; bootstrap metric table)."""
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import pandas as pd
from matplotlib import pyplot as plt

HERE = Path(os.environ["SAKI_CLASSIFIER_RELEASE_DIR"])
A = HERE / "aggregate_O"
COHORT = {"internal": "MIMIC-IV + eICU internal test set", "external": "AUMC external test set"}
COL = {"DR vs RR": "#1f77b4", "DR vs PW": "#d62728", "RR vs PW": "#2ca02c"}


def main():
    roc = pd.read_csv(A / "roc_grid_24h.csv")
    met = pd.read_csv(A / "metrics_24h_bootstrap2000.csv")
    cnt = pd.read_csv(A / "test_class_counts_24h.csv").set_index("split")
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "svg.fonttype": "none",
                         "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2))
    for ax, split, letter in zip(axes, ["internal", "external"], ["A", "B"]):
        m = met[met.split == split].set_index("metric").estimate
        for lab, col in COL.items():
            d = roc[(roc.split == split) & (roc.pair == lab)].sort_values("fpr")
            ax.step(d.fpr, d.tpr, where="post", color=col, lw=2, label=f"{lab} (AUC {m['auc ' + lab]:.3f})")
        ax.plot([0, 1], [0, 1], "k--", lw=1.2)
        ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
        ax.set_xlim(-0.01, 1.01); ax.set_ylim(-0.01, 1.01); ax.set_aspect("equal")
        ax.set_title(f"{COHORT[split]} (n = {int(cnt.loc[split, 'n']):,})\nmacro one-versus-one AUC {m['macro_ovo_auc']:.3f}",
                     fontsize=11)
        ax.legend(loc="lower right", frameon=False, title="Subphenotype pair")
        ax.text(-0.12, 1.06, letter, transform=ax.transAxes, fontsize=18, fontweight="bold")
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(HERE / f"Figure5_pairwise_ROC_24h_O.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    fig.savefig(HERE / "Figure5_pairwise_ROC_24h_O.tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


if __name__ == "__main__":
    main()
