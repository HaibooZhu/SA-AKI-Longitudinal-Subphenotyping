"""Plot Figure S8 from disclosure-checked aggregate calibration summaries."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator, StrMethodFormatter
import numpy as np

LABELS = ("RR", "DR", "PW")
TEST_SETS = (
    ("internal", "Internal test set (MIMIC-IV and eICU)", 1227, "#37668C", "o"),
    ("external", "External test set (AUMC)", 2183, "#B6693E", "s"),
)


def draw(receipt_path, output):
    receipt = json.loads(receipt_path.read_text())
    assert receipt["calibration_gate_pass"] and receipt["comparisons"] == 12
    bins = receipt["bins"]
    coefficients = {(r["split"], r["category"]): r for r in receipt["recalibration"]}
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "pdf.fonttype": 42, "svg.fonttype": "none",
    })
    fg, axes = plt.subplots(2, 3, figsize=(7.2, 5.85))
    fg.subplots_adjust(left=.11, right=.98, bottom=.12, top=.87, wspace=.38, hspace=.53)
    axes_flat = axes.ravel()
    for row, (split, label, n_test, color, marker) in enumerate(TEST_SETS):
        fg.text(.11, .935 - .45*row, f"{label} | n = {n_test:,}", fontsize=10, weight="semibold")
        for col, category in enumerate(LABELS):
            ax = axes[row, col]
            coef = coefficients[split, category]
            summaries = [r for r in bins if r["split"] == split and r["category"] == category]
            assert sum(r["n"] for r in summaries) == n_test and all(r["n"] >= 10 for r in summaries)
            x = np.array([r["mean_predicted"] for r in summaries])
            y = np.array([r["observed_fraction"] for r in summaries])
            lo = np.array([r["lower95"] for r in summaries])
            hi = np.array([r["upper95"] for r in summaries])
            ax.plot([0,1], [0,1], color="#888888", linestyle="--", lw=.8, zorder=1)
            ax.errorbar(x, y, yerr=[np.maximum(0, y-lo), np.maximum(0, hi-y)],
                        color=color, marker=marker, ms=3.4, capsize=1.7, elinewidth=.8, lw=1.25, zorder=3)
            ax.set(xlim=(-.025, 1.025), ylim=(-.025, 1.025), aspect="equal")
            ax.xaxis.set_major_locator(MultipleLocator(.25))
            ax.yaxis.set_major_locator(MultipleLocator(.25))
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
            ax.grid(axis="y", color="#eeeeee", lw=.5, zorder=0)
            ax.tick_params(labelsize=7, length=2.5, width=.6)
            ax.set_title(category, loc="left", pad=5)
            ax.text(-.18, 1.039, chr(65 + row*3 + col), transform=ax.transAxes,
                    fontsize=10.5, fontweight="bold")
            ax.text(.05, .93, f"Intercept {coef['intercept']:.3f}\nSlope      {coef['slope']:.3f}",
                    va="top", fontsize=7.4, transform=ax.transAxes)
    for ax in axes_flat:
        assert len(ax.lines) >= 2
    fg.supxlabel("Mean predicted probability", fontsize=9, y=.055)
    fg.supylabel("Observed proportion", fontsize=9, x=.023)

    output.mkdir(parents=True, exist_ok=True)
    fg.savefig(output/"Figure_S_calib.png", dpi=300, facecolor="white")
    fg.savefig(output/"Figure_S_calib.tiff", dpi=600, facecolor="white",
               pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fg)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, help="Aggregate JSON from calibration_24h.py --bins")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    draw(args.receipt, args.output)
