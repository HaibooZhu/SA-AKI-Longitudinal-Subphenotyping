"""R2 supplementary classifier items for the O retrain, in the R1 formal-supplement layout.

Table S7 (A pairwise, B class-level with 2,000-draw patient bootstrap CIs), Table S20 (A AUC (95% CI), B paired
difference vs 24 h; R1 1,000 class-stratified bootstrap), Figure S7 (window discrimination; R1 plot_windows.py
code) and Figure S8 (SHAP; R1 plot_shap.py code, label map extended for features new to the top 15).
Inputs: released aggregates in aggregate_O/ only."""
import os
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(os.environ["SAKI_CLASSIFIER_RELEASE_DIR"])
A = HERE / "aggregate_O"
OUT = HERE / "supplement_O"
OUT.mkdir(exist_ok=True)


def f3(x):
    return f"{x:.3f}"


def num(x):
    t = f"{x:.3f}"
    return t.replace("-", "−") if x < 0 and float(t) != 0 else t.lstrip("-")


def est_ci(m, split, key):
    r = m[(m.split == split) & (m.metric == key)].iloc[0]
    if min(r.estimate, r.lower95) < 0:
        return f"{num(r.estimate)} ({num(r.lower95)} to {num(r.upper95)})"
    return f"{r.estimate:.3f} ({r.lower95:.3f}–{r.upper95:.3f})"


def signed(x):
    s = f"{abs(x):.3f}"
    return ("−" if x < 0 and float(s) != 0 else "+") + s


# ---------------- Table S7
m = pd.read_csv(A / "metrics_24h_bootstrap2000.csv")
cnt = pd.read_csv(A / "test_class_counts_24h.csv").set_index("split")
rows = []
for a, b in [("DR", "RR"), ("DR", "PW"), ("RR", "PW")]:
    rows.append({"Pair": f"{a} vs {b}",
                 "Internal N": int(cnt.loc["internal", a] + cnt.loc["internal", b]),
                 "Internal AUC (95% CI)": est_ci(m, "internal", f"auc {a} vs {b}"),
                 "External N": int(cnt.loc["external", a] + cnt.loc["external", b]),
                 "External AUC (95% CI)": est_ci(m, "external", f"auc {a} vs {b}")})
pd.DataFrame(rows).to_csv(OUT / "TableS7A_O_pairwise.csv", index=False)
rows = []
for split, lab in [("internal", "Internal"), ("external", "External")]:
    for c in ["DR", "RR", "PW"]:
        rows.append({"Test set": lab, "Class": c, "N": int(cnt.loc[split, c]),
                     "PPV (precision)": est_ci(m, split, f"{c} PPV"),
                     "NPV [new]": est_ci(m, split, f"{c} NPV"),
                     "Sensitivity (recall)": est_ci(m, split, f"{c} sensitivity"),
                     "Specificity [new]": est_ci(m, split, f"{c} specificity"),
                     "F1": est_ci(m, split, f"{c} F1"),
                     "Calibration intercept": est_ci(m, split, f"{c} calibration intercept"),
                     "Calibration slope": est_ci(m, split, f"{c} calibration slope")})
pd.DataFrame(rows).to_csv(OUT / "TableS7B_O_class.csv", index=False)
sa = pd.read_csv(OUT / "TableS7A_O_pairwise.csv"); sb = pd.read_csv(OUT / "TableS7B_O_class.csv")
sa.insert(0, "R1 row label", "A. Pairwise discrimination | " + sa.Pair)
sb.insert(0, "R1 row label", "B. Class-specific performance and calibration | " + sb["Test set"] + " | " + sb.Class)
pd.concat([sa, sb], ignore_index=True).to_csv(OUT / "TableS7_O_combined.csv", index=False)

# ---------------- Table S20
ci = pd.read_csv(A / "auc_confidence_intervals.csv")
ch = pd.read_csv(A / "paired_changes_vs24h.csv")
KEYS = [("auc_ovo_macro", "Macro OvO AUC"), ("auc_DR_RR", "DR vs RR"), ("auc_DR_PW", "DR vs PW"), ("auc_RR_PW", "RR vs PW")]
ra, rb = [], []
for split, lab in [("internal", "Internal"), ("external", "External")]:
    for h in [6, 12, 18, 24, 30, 36]:
        row = {"Test set": lab, "Window (h)": h}
        for k, name in KEYS:
            r = ci[(ci.split == split) & (ci.hours == h) & (ci.metric == k)].iloc[0]
            row[name] = f"{r.auc:.3f} ({r.lower95:.3f}–{r.upper95:.3f})"
        ra.append(row)
        if h == 24:
            continue
        row = {"Test set": lab, "Window (h)": h}
        for k, name in KEYS:
            r = ch[(ch.split == split) & (ch.hours == h) & (ch.metric == k)].iloc[0]
            row[name] = f"{signed(r.delta_auc)} ({signed(r.lower95)} to {signed(r.upper95)})"
        rb.append(row)
pd.DataFrame(ra).to_csv(OUT / "TableS20A_O_auc_by_window.csv", index=False)
pd.DataFrame(rb).to_csv(OUT / "TableS20B_O_difference_vs_24h.csv", index=False)
ta = pd.DataFrame(ra); tb = pd.DataFrame(rb)
ta.insert(0, "R1 row label", "A. AUC (95% CI) by observation window | " + ta["Test set"] + " | " + ta["Window (h)"].astype(str))
tb.insert(0, "R1 row label", "B. Paired difference from the 24-hour window (95% CI) | " + tb["Test set"] + " | " + tb["Window (h)"].astype(str))
pd.concat([ta, tb], ignore_index=True).to_csv(OUT / "TableS20_O_combined.csv", index=False)

# ---------------- Figure S7 (R1 plot_windows.py, unchanged drawing code)
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'],
                     'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8, 'legend.fontsize': 8,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.8), sharex=True, sharey=True)
for ax, key, title, letter in zip(axs.flat, ['auc_DR_PW', 'auc_ovo_macro', 'auc_DR_RR', 'auc_RR_PW'],
                                  ['DR versus PW', 'Overall macro OvO', 'DR versus RR', 'RR versus PW'], 'abcd'):
    for split, color, marker, label in [('internal', '#37668C', 'o', 'Internal'), ('external', '#B6693E', 's', 'External AUMC')]:
        z = ci[(ci.metric == key) & (ci.split == split)].sort_values('hours')
        ax.fill_between(z.hours.to_numpy(), z.lower95.to_numpy(), z.upper95.to_numpy(), color=color, alpha=.12, lw=0)
        ax.plot(z.hours, z.auc, color=color, marker=marker, ms=3.8, lw=1.5, label=label)
    ax.axvline(24, color='#888888', ls='--', lw=.8, zorder=0)
    ax.set_title(title, loc='left', pad=7); ax.text(-.15, 1.06, letter, transform=ax.transAxes, fontweight='bold', fontsize=11)
    ax.set_xticks([6, 12, 18, 24, 30, 36]); ax.set_ylim(.5, 1.0); ax.set_yticks(np.arange(.5, 1.01, .1))
    ax.grid(axis='y', color='#eeeeee', lw=.5)
for ax in axs[:, 0]:
    ax.set_ylabel('AUC')
for ax in axs[-1, :]:
    ax.set_xlabel('Hours after SA-AKI onset')
handles, labels = axs[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=2, bbox_to_anchor=(.54, 1.01), frameon=False)
fig.subplots_adjust(left=.1, right=.98, bottom=.1, top=.91, wspace=.22, hspace=.36)
fig.savefig(HERE / 'FigureS7_window_discrimination_O.png', dpi=300, bbox_inches='tight')
fig.savefig(HERE / 'FigureS7_window_discrimination_O.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
plt.close(fig)

# ---------------- Figure S8 (R1 plot_shap.py, label map extended)
x = pd.read_csv(A / 'shap_mean_abs_by_feature_24h.csv').sort_values('total', ascending=False).head(15)
assert np.allclose(x[['DR', 'RR', 'PW']].sum(axis=1), x.total, atol=1e-5)
NAMES = {'crea_divide_basecrea': 'SCr/bSCr ratio', 'creatinine': 'Serum creatinine', 'hemoglobin': 'Hemoglobin',
         'urineoutput': 'Urine output', 'resp_rate': 'Respiratory rate', 'calcium': 'Calcium', 'bilirubin': 'Bilirubin',
         # added for features that enter the top 15 in the O retrain
         'sodium': 'Sodium', 'temperature': 'Temperature', 'mbp': 'Mean blood pressure'}


def label(f):
    for base, name in NAMES.items():
        if f.startswith(base + '_'):
            suffix = f[len(base) + 1:]
            if suffix.startswith('diff_'):
                a, b = suffix.split('_')[1:]
                return f'{name}, change from window {a} to {b}'
            return name + ', ' + {'max': 'maximum', 'min': 'minimum', 'mean': 'mean'}[suffix]
    raise ValueError(f)


plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
fig, ax = plt.subplots(figsize=(8.4, 6.1)); y = np.arange(len(x)); left = np.zeros(len(x))
for name, color in [('DR', '#1f77b4'), ('RR', '#2ca02c'), ('PW', '#d62728')]:
    ax.barh(y, x[name], left=left, height=.65, color=color, label=name); left += x[name].to_numpy()
ax.errorbar(x.total, y, xerr=x.fold_sd_total, fmt='none', ecolor='black', elinewidth=.8, capsize=2)
for yy, total, sd in zip(y, x.total, x.fold_sd_total):
    ax.text(total + sd + .011, yy, f'{total:.2f}', va='center', fontsize=8)
ax.set_yticks(y, [label(f) for f in x.feature]); ax.invert_yaxis(); ax.set_xlim(0, max(x.total + x.fold_sd_total) * 1.17)
ax.set_xlabel('Mean |SHAP value| (raw-margin scale), averaged across the five fold models', fontsize=8)
ax.legend(loc='lower right', frameon=False); fig.tight_layout()
fig.savefig(HERE / 'FigureS8_SHAP_24h_O.png', dpi=300, bbox_inches='tight')
fig.savefig(HERE / 'FigureS8_SHAP_24h_O.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
plt.close(fig)
print("done")
