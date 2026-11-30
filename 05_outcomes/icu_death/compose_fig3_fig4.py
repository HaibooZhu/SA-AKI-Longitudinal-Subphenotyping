"""R2 final artwork with the 2026-11-14 layout corrections.
Changes: Figure 4 survival column narrower (x-label no longer clipped); residue of the R1 y-axis title left of the
MIMIC-IV column removed; R1 closing parenthesis of the AUMC fluid-balance x-label restored; Figure 3C number-at-risk
labels moved left so they no longer touch the counts. Data, curves and p values unchanged.

Compose R2 Figures 3 and 4 from the R1 submitted TIFs: only the survival panels are replaced
(Figure 3C: ICU survival by subphenotype; Figure 4 survival column: ICU survival in the matched sets).
All other panels are the R1 pixels unchanged. Panels drawn at 600 dpi to the exact R1 region size."""
import io
import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from PIL import Image

E = Path(os.environ["SAKI_C4_PLOT_AGGREGATES_DIR"])
R1F = Path(os.environ["SAKI_R1_FIGURE_DIR"])
OUT = Path(os.environ["SAKI_COMPOSED_FIGURE_DIR"])
DPI = 600
KM_COL = {"DR": "#619CFF", "RR": "#00BA38", "PW": "#F8766D"}
RESP = [("responsive", "#3fc968"), ("Non-responsive", "#74a8ff"), ("No diuretic", "#f8746a")]
km = pd.read_csv(E / "C4_km_curves.csv")
risk = pd.read_csv(E / "C4_km_risk.csv", dtype={"n_risk": str})
st = pd.read_csv(E / "C4_km_stats.csv")


def p_text(p):
    return "p < 0.0001" if p < 1e-4 else f"p = {p:.2g}"


def curve(ax, d, col, lw=0.9):
    d = d[d.surv.notna()].sort_values("time")
    ax.step(d.time, d.surv, where="post", color=col, lw=lw)
    ax.fill_between(d.time, d.lower, d.upper, step="post", color=col, alpha=0.25, lw=0)


def axes_style(ax, fs):
    ax.set_xlim(-1, 31)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0], ["0.00", "0.25", "0.50", "0.75", "1.00"])
    for n, sp in ax.spines.items():
        sp.set_visible(n in ("left", "bottom"))
        sp.set_linewidth(0.6)
    ax.tick_params(labelsize=fs - 1, length=2, width=0.6, pad=1.5)


def render(fig):
    buf = io.BytesIO()
    fig.savefig(buf, dpi=DPI, format="png")
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def fig3c(w, h):
    fs = 7.5
    fig = plt.figure(figsize=(w / DPI, h / DPI))
    fig.text(0.01, 0.985, "C", fontsize=13, va="top")
    for k, (co, name) in enumerate([("mimic", "MIMIC-IV"), ("aumc", "AUMC"), ("eicu", "eICU")]):
        pn = f"fig3C|{co}"
        x0 = 0.088 + k * 0.315
        ax = fig.add_axes([x0, 0.43, 0.24, 0.46])
        for g in ("DR", "RR", "PW"):
            curve(ax, km[(km.panel == pn) & (km.arm == g)], KM_COL[g])
        ax.text(1.5, 0.2, p_text(st.loc[st.panel == pn, "logrank_p"].iloc[0]), fontsize=fs)
        axes_style(ax, fs)
        ax.set_xlabel("Follow up time (days)", fontsize=fs, labelpad=1)
        ax.set_ylabel("ICU survival probability", fontsize=fs - 0.5, labelpad=2)
        ax.set_title(name, fontsize=fs + 2, pad=4)
        for g in ("DR", "RR", "PW"):
            ax.plot([], [], color=KM_COL[g], label=g)
        ax.legend(loc="lower right", fontsize=fs - 1, frameon=False, handlelength=1.2, labelspacing=0.15)
        rax = fig.add_axes([x0, 0.01, 0.24, 0.19], sharex=ax)
        rax.set_ylim(0, 4)
        for i, g in enumerate(("DR", "RR", "PW")):
            r = risk[(risk.panel == pn) & (risk.arm == g)].sort_values("time")
            rax.text(-0.10, 3 - i, g, color=KM_COL[g], transform=rax.get_yaxis_transform(), ha="right",
                     va="center", fontsize=fs - 1)
            for t, n in zip(r.time, r.n_risk):
                rax.text(t, 3 - i, n, ha="center", va="center", fontsize=fs - 1)
        rax.text(-0.02, 4.1, "Number at risk", transform=rax.get_yaxis_transform(), ha="left", va="bottom",
                 fontsize=fs, fontweight="bold")
        rax.axis("off")
    return render(fig)


ROWS4 = [(354, 900), (966, 1515), (1566, 2115)]   # R1 pixel rows of the RR/DR/PW panels


def fig4_column(co, w, h, y0):
    fs = 5.5
    fig = plt.figure(figsize=(w / DPI, h / DPI))
    for i, g in enumerate(("RR", "DR", "PW")):
        pn = f"fig4|{co}|{g}"
        top, bot = ROWS4[i]
        ax = fig.add_axes([0.3, 1 - (bot - y0) / h, 0.62, (bot - top) / h])
        for lab, col in RESP:
            curve(ax, km[(km.panel == pn) & (km.arm == lab)], col, lw=0.8)
        ax.text(1.5, 0.2, p_text(st.loc[st.panel == pn, "logrank_p"].iloc[0]), fontsize=fs + 0.5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.4))
        axes_style(ax, fs)
        ax.set_ylabel("ICU survival probability", fontsize=fs, labelpad=1)
        ax.tick_params(labelbottom=i == 2)
        if i == 2:
            ax.set_xlabel("Follow up time (days)", fontsize=fs + 0.5, labelpad=1)
    return render(fig)


def title_patch(w, h, text):
    fig = plt.figure(figsize=(w / DPI, h / DPI))
    fig.text(0.5, 0.5, text, fontsize=7.5, ha="center", va="center")
    return render(fig)


def paste(base, box, panel):
    x0, y0, x1, y1 = box
    assert abs(panel.size[0] - (x1 - x0)) <= 2 and abs(panel.size[1] - (y1 - y0)) <= 2, (panel.size, box)
    panel = panel.resize((x1 - x0, y1 - y0), Image.LANCZOS)
    base.paste(Image.new("RGB", (x1 - x0, y1 - y0), "white"), (x0, y0))
    base.paste(panel, (x0, y0))


EU = Path(os.environ["SAKI_EICU_FIGURE_INPUT_DIR"])
# Figure 3A eICU column: R1 pixel geometry (y ticks 0/100 at base / base-383; 8 bars at the R1 x spans)
A_ROWS = {"RR": (617.5, 233, 614), "DR": (1037.5, 660, 1031), "PW": (1457.5, 1075, 1460)}  # y(0), interior top, bottom
A_X = (1518, 2146)
A_BARS = [(1542, 1587), (1618, 1663), (1693, 1739), (1769, 1815), (1845, 1891), (1921, 1966), (1997, 2042), (2072, 2118)]
A_TIMES = [0, 1, 5, 9, 13, 17, 21, 25]
A_COL = [(5, (84, 176, 99)), (0, (144, 214, 141)), (1, (245, 184, 119)), (2, (244, 114, 83)), (3, (203, 46, 44)),
         (4, (66, 62, 63))]  # bottom to top: discharged alive, no AKI, AKI I-III, death (colours sampled from R1)
# Figure 3B eICU rows: x(v) = x0 + k*v from the R1 tick marks; bar rows of RR, DR, PW
B_PANELS = {"extent": (2581.0, 6.875, (2585, 3265), [(955, 1023), (1041, 1108), (1126, 1193)],
                       [("Full recovery", (242, 246, 169)), ("Partial recovery", (244, 165, 94)),
                        ("Worsening function", (219, 63, 59))]),
            "timing": (3325.5, 6.85, (3329, 4007), [(956, 1024), (1041, 1110), (1127, 1196)],
                       [("Persistent", (157, 216, 103)), ("Transient", (75, 171, 90))])}


def patch_fig3ab_eicu(img):
    """Redraw the eICU bars of Figure 3A/3B (O labels, authorized unsuppressed aggregates) on the R1 pixels."""
    from PIL import ImageDraw
    d = ImageDraw.Draw(img)
    st = pd.read_csv(EU / "fig3A_states_eicu_O_unsuppressed.csv")
    for g, (y0v, top, bot) in A_ROWS.items():
        d.rectangle([A_X[0], top, A_X[1], bot], fill="white")
        for (xa, xb), t in zip(A_BARS, A_TIMES):
            cum = 0.0
            for code, col in A_COL:
                v = float(st[(st.group == g) & (st.time == t) & (st.state == code)].percent.iloc[0])
                ya, yb = y0v - 3.83 * (cum + v), y0v - 3.83 * cum
                cum += v
                ya, yb = max(ya, top), min(yb, bot + 1)
                if yb - ya >= 0.5:
                    d.rectangle([xa, round(ya), xb, round(yb) - 1], fill=col)
    s16 = json.load(open(EU / "course_eicu_O.json"))["S16"]
    for name, (x0, k, (ia, ib), rows_, cats) in B_PANELS.items():
        d.rectangle([ia, rows_[0][0], ib, rows_[-1][1]], fill="white")
        for g, (ya, yb) in zip(("RR", "DR", "PW"), rows_):
            cum = 0.0
            for cat, col in cats:
                v = float(s16[g][cat][1])
                xa_, xb_ = x0 + k * cum, x0 + k * (cum + v)
                cum += v
                xa_, xb_ = max(xa_, ia), min(xb_, ib + 1)
                if xb_ - xa_ >= 0.5:
                    d.rectangle([round(xa_), ya, round(xb_) - 1, yb], fill=col)
    return img


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    f3 = Image.open(R1F / "JTIM_Figure_3.tif").convert("RGB")
    box = (0, 1807, f3.size[0], 3065)
    paste(f3, box, fig3c(box[2] - box[0], box[3] - box[1]))
    patch_fig3ab_eicu(f3)
    f3.save(OUT / "JTIM_Figure_3_R2.tif", dpi=(DPI, DPI), compression="tiff_lzw")
    f3.resize((f3.size[0] // 3, f3.size[1] // 3)).save(OUT / "JTIM_Figure_3_R2_preview.png")
    f4 = Image.open(R1F / "JTIM_Figure_4.tif").convert("RGB")
    for co, box, tbox in (("mimic", (1356, 330, 2060, 2265), (1510, 245, 2060, 330)),
                          ("aumc", (3285, 330, 4075, 2265), (3440, 245, 4075, 330))):
        paste(f4, box, fig4_column(co, box[2] - box[0], box[3] - box[1], box[1]))
        paste(f4, tbox, title_patch(tbox[2] - tbox[0], tbox[3] - tbox[1], "ICU survival"))
    from PIL import ImageDraw
    ImageDraw.Draw(f4).rectangle([1348, 330, 1355, 2149], fill="white")  # residue of the R1 y-axis title (MIMIC-IV)
    r1 = Image.open(R1F / "JTIM_Figure_4.tif").convert("RGB")
    f4.paste(r1.crop((3285, 2200, 3300, 2245)), (3285, 2200))  # ")" of the AUMC fluid-balance x-label (R1 pixels)
    f4.save(OUT / "JTIM_Figure_4_R2.tif", dpi=(DPI, DPI), compression="tiff_lzw")
    f4.resize((f4.size[0] // 3, f4.size[1] // 3)).save(OUT / "JTIM_Figure_4_R2_preview.png")


if __name__ == "__main__":
    main()
