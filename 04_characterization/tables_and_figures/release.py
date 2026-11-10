"""Release: small-cell suppression (counts 1-9 -> '<10') with complementary suppression so that no suppressed
cell can be derived from row totals (Overall = RR + DR + PW) or, for exhaustive category blocks, from column totals.
Writes release copies under out/release/. Inputs are the aggregate files produced by table1_eicu.py, course_eicu.py
and fig2_eicu.py; nothing patient-level is read here."""
import json, os, re
from pathlib import Path
import numpy as np, pandas as pd

B = Path(os.environ["SAKI_EICU_DESCRIPTIVE_DIR"]) / "out"
REL = B / "release"; REL.mkdir(exist_ok=True)
G = ["RR", "DR", "PW"]


def protect(C, has_overall, exhaustive):
    """C: DataFrame of int counts (rows = categories, cols = groups [+ Overall]). Returns boolean mask of suppressed cells."""
    S = (C >= 1) & (C <= 9)
    gcols = [c for c in C.columns if c != "Overall"]
    changed = True
    while changed:
        changed = False
        if has_overall:  # row constraint: Overall = sum(groups)
            for r in C.index:
                if S.loc[r].sum() == 1:
                    cand = C.loc[r, gcols][~S.loc[r, gcols]]
                    cand = cand[cand > 0]
                    if len(cand) == 0:
                        cand = C.loc[r, ["Overall"]]
                    S.loc[r, cand.idxmin()] = True; changed = True
        else:  # rows without Overall: no row constraint
            pass
        if exhaustive:  # column constraint: categories sum to the shown column total
            for c in C.columns:
                if S[c].sum() == 1:
                    cand = C[c][~S[c]]; cand = cand[cand > 0]
                    if len(cand):
                        S.loc[cand.idxmin(), c] = True; changed = True
    return S


def parse(v):
    m = re.match(r"^\s*(\d+) \(", str(v))
    return int(m.group(1)) if m else None


def release_table1(which):
    t = pd.read_csv(B / f"Table1_eicu_{which}.csv", dtype=str).fillna("")
    t = t[~t.Characteristic.str.startswith("AKD candidate") & ~t.Characteristic.str.startswith("AKI course") & ~t.Characteristic.str.startswith("Peak AKI stage 3 within")]
    cols = ["Overall", "RR", "DR", "PW"]
    blocks = {"disc": ["Home", "Home health care services / Nursing Home", "Rehabilitation", "Nursing Facility", "Other hospital", "Death + Hospice", "Other"],
              "crit": ["Both", "Creatinine only", "Urine output only"], "stage": ["1", "2", "3"]}
    inblock = {r for v in blocks.values() for r in v}
    out = t.copy()
    def apply(rows, exhaustive):
        idx = out.index[out.Characteristic.isin(rows)]
        C = out.loc[idx, cols].map(parse)
        if C.isna().any().any():
            return
        S = protect(C.astype(int), True, exhaustive)
        for i in idx:
            for c in cols:
                if S.loc[i, c]:
                    out.loc[i, c] = "<10" if 1 <= C.loc[i, c] <= 9 else "suppressed"
    for rows in blocks.values():
        apply(rows, True)
    for i in out.index:
        if out.loc[i, "Characteristic"] not in inblock and any(parse(out.loc[i, c]) is not None for c in cols):
            apply([out.loc[i, "Characteristic"]], False)
    out = out.drop(columns=["has_cell_lt10"])
    out.to_csv(REL / f"Table1_eicu_{which}_release.csv", index=False)
    return out


def release_course(which):
    res = json.loads((B / f"course_eicu_{which}.json").read_text())
    rows = []
    for blk, levels in (("S11_onset", ["1", "2", "3"]), ("S11_peak", ["1", "2", "3"]), ("S11_endpoint", ["0", "1", "2", "3"])):
        C = pd.DataFrame({g: {l: res[blk][g][l][0] for l in levels} for g in ["All"] + G}).rename(columns={"All": "Overall"})
        P = pd.DataFrame({g: {l: res[blk][g][l][1] for l in levels} for g in ["All"] + G}).rename(columns={"All": "Overall"})
        S = protect(C, True, True)
        for l in levels:
            rows.append({"block": blk, "level": l, **{c: ("<10" if S.loc[l, c] and C.loc[l, c] < 10 else ("suppressed" if S.loc[l, c] else f"{C.loc[l, c]} ({P.loc[l, c]:.1f})")) for c in C.columns},
                         "p": res[blk]["p_chi2"]})
    for k, v in res["S15"].items():
        C = pd.DataFrame({c: {k: v[c][0]} for c in ["Overall"] + G}); S = protect(C, True, False)
        rows.append({"block": "S15", "level": k, **{c: ("<10" if S.loc[k, c] and C.loc[k, c] < 10 else ("suppressed" if S.loc[k, c] else f"{v[c][0]} ({v[c][1]:.1f})")) for c in C.columns}, "p": v["p"]})
    s16 = res["S16"]
    for blk, levels in (("S16_extent", ["Full recovery", "Partial recovery", "Worsening function"]), ("S16_timing", ["Transient", "Persistent"])):
        C = pd.DataFrame({g: {l: s16[g][l][0] for l in levels} for g in G}); S = protect(C, False, True)
        for l in levels:
            rows.append({"block": blk, "level": l, **{g: ("<10" if S.loc[l, g] and C.loc[l, g] < 10 else ("suppressed" if S.loc[l, g] else f"{s16[g][l][0]} ({s16[g][l][1]:.2f})")) for g in G},
                         "p": s16["p_extent" if blk.endswith("extent") else "p_timing"]})
    rows.append({"block": "S16_n_evaluable", "level": "n", **{g: str(s16[g]["n_evaluable"]) for g in G}})
    for k in [x for x in res if x.startswith("S17")]:
        rows.append({"block": k, "level": "median [Q1,Q3] days", **res[k]})
    pd.DataFrame(rows).to_csv(REL / f"S11_S15_S16_S17_eicu_{which}_release.csv", index=False)


def release_fig3a(which):
    f = pd.read_csv(B / f"fig3A_states_eicu_{which}_unsuppressed.csv")
    out = []
    for (g, t), sub in f.groupby(["group", "time"]):
        C = sub.set_index("state")[["count"]].rename(columns={"count": "n"})
        S = protect(C, False, True)
        sub = sub.copy(); sub["percent_release"] = np.where(S.loc[sub.state, "n"].values, np.nan, sub.percent)
        out.append(sub[["group", "time", "state", "percent_release"]])
    pd.concat(out).to_csv(REL / f"fig3A_states_eicu_{which}_release.csv", index=False)


for w in ("R1", "O"):
    release_table1(w); release_course(w); release_fig3a(w)
    for f in (B / f"fig2_{w}").glob("*.csv"):
        (REL / f"fig2_{w}").mkdir(exist_ok=True)
        pd.read_csv(f).to_csv(REL / f"fig2_{w}" / f.name, index=False)  # means only, already masked at <10 admissions
print(sorted(str(p.relative_to(REL)) for p in REL.rglob("*.csv")))
