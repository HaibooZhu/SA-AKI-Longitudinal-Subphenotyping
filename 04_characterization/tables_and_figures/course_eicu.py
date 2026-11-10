"""eICU S11 (stage at onset/peak/endpoint), S15 (comorbidities), S16 (recovery extent/timing, R1 recovery-v2
notebook logic), S17 (onset->peak/endpoint, R1 course notebook logic) and Figure 3A daily-state composition (R1
step3-2 notebook logic), for R1 labels (fidelity) and O primary labels. Aggregates only; patient-level frames stay
in memory; one private per-patient recovery file is written under private/ for reuse."""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

SRV = Path(os.environ["SAKI_SOURCE_ROOT"]); E = SRV / "00.data_eicu"
B = Path(os.environ["SAKI_EICU_DESCRIPTIVE_DIR"])
OLAB = Path(os.environ["SAKI_EICU_UO_DIR"]) / "primary/eicu_O_primary_labels.csv"
which = sys.argv[1]
lab = pd.read_csv(SRV / "03.eICU_SAKI_trajCluster/sk_survival.csv")[["stay_id", "groupHPD"]]
if which == "O":
    o = pd.read_csv(OLAB).rename(columns={"group": "groupHPD"}); assert set(o.stay_id) == set(lab.stay_id); lab = o
all_ids = set(lab.stay_id)
NAME = {2: "RR", 1: "DR", 3: "PW"}
res = {}

# ---- S11 + S17 from eicu_sk_first_and_max_stage.csv
st = pd.read_csv(E / "disease_definition/AKI/eicu_sk_first_and_max_stage.csv").merge(lab, on="stay_id", validate="one_to_one")
assert len(st) == len(lab)


def tab(col, levels):
    out = {}
    for g in (None, 2, 1, 3):
        x = st[col] if g is None else st.loc[st.groupHPD == g, col]
        out["All" if g is None else NAME[g]] = {str(l): [int((x == l).sum()), round(100 * (x == l).mean(), 1)] for l in levels}
    ct = pd.crosstab(st[col], st.groupHPD)
    out["p_chi2"] = float(stats.chi2_contingency(ct, correction=False).pvalue)
    return out


res["S11_onset"] = tab("first_aki_stage", [1, 2, 3]); res["S11_peak"] = tab("max_aki_stage", [1, 2, 3])
res["S11_endpoint"] = tab("aki_endstage", [0, 1, 2, 3])


def medq(x):
    x = x.dropna(); return f"{x.median():.1f} [{x.quantile(.25):.1f},{x.quantile(.75):.1f}] (n={len(x)})"


s1 = st[st.first_aki_stage == 1]
pk = s1[s1.max_aki_stage != s1.first_aki_stage]
res["S17_onset_to_peak_firststage1_maxchanged"] = {NAME[g]: medq((pk.max_aki_time - pk.first_aki_onset)[pk.groupHPD == g] / 24) for g in (2, 1, 3)}
res["S17_onset_to_peak_firststage1_all"] = {NAME[g]: medq((s1.max_aki_time - s1.first_aki_onset)[s1.groupHPD == g] / 24) for g in (2, 1, 3)}
res["S17_onset_to_endpoint_firststage1"] = {NAME[g]: medq((s1.aki_endtime - s1.first_aki_onset)[s1.groupHPD == g] / 24) for g in (2, 1, 3)}
res["S17_onset_to_endpoint_all"] = {NAME[g]: medq((st.aki_endtime - st.first_aki_onset)[st.groupHPD == g] / 24) for g in (2, 1, 3)}

# ---- S15 comorbidities
dx = pd.read_csv(E / "diag_icd/df_eicu_diag_icd.csv")
dx = lab.merge(dx.drop_duplicates("stay_id"), on="stay_id", how="left")
s15 = {}
for c in ["Myocardial infarct", "Congestive heart failure", "Hepatic", "Diabetes", "Hypertension", "Respiratory failure", "Septic shock", "Acidosis"]:
    v = dx[c].fillna(0).astype(int); row = {}
    for g in (None, 2, 1, 3):
        x = v if g is None else v[dx.groupHPD == g]
        row["Overall" if g is None else NAME[g]] = [int(x.sum()), round(100 * x.mean(), 1)]
    ct = pd.crosstab(v, dx.groupHPD); chi = stats.chi2_contingency(ct, correction=False)
    row["p"] = float(chi.pvalue); row["min_expected"] = float(chi.expected_freq.min()); s15[c] = row
res["S15"] = s15

# ---- S16 recovery (R1 recovery-v2 notebook, eICU)
ids = lab.stay_id.tolist()
tm = st[["stay_id", "first_aki_onset", "aki_endtime", "aki_endstage"]].copy(); tm["los_saaki"] = tm.aki_endtime - tm.first_aki_onset
ds = pd.read_csv(E / "disease_definition/AKI/eicu_kdigo_stages_based_time.csv")
ds = ds[ds.time >= 0]; ds = ds[ds.stay_id.isin(all_ids)]
keep = ds[ds.time >= 2].stay_id.unique(); ds = ds[ds.stay_id.isin(keep)]
rec = []
for sid, j in ds.groupby("stay_id", sort=False):
    r = {"stay_id": sid}
    for ss, pre in (("aki_stage_creat", "crea_"), ("aki_stage_uo", "uo_"), ("aki_stage", "")):
        v = j[ss].tolist()
        r[f"state_{pre}start"] = j.loc[j.time == 0, ss].tolist()[0]
        r[f"state_{pre}max"] = sorted(v[1:-1])[-1]
        r[f"state_{pre}end"] = v[-1]
    rec.append(r)
df = pd.DataFrame(rec).drop(columns="state_end").merge(tm[["stay_id", "aki_endstage"]].rename(columns={"aki_endstage": "state_end"}), on="stay_id", how="left")


def change(d, t0, tm_, t1, tc):
    d[tc] = np.nan; d[tc] = d[tc].astype(object)
    d.loc[(d[tm_] >= d[t0]) & (d[tm_] >= d[t1]) & (d[t1] == 0), tc] = "CB"
    d.loc[(d[tm_] >= d[t0]) & (d[tm_] >= d[t1]) & (d[t1] != 0), tc] = "PB"
    d.loc[(d[tm_] <= d[t0]) & (d[t1] <= d[tm_]) & (d[t1] != 0), tc] = "PB"
    d.loc[(d[tm_] <= d[t0]) & (d[t1] <= d[tm_]) & (d[t1] == 0), tc] = "CB"
    d.loc[(d[tm_] >= d[t0]) & (d[t1] >= d[tm_]), tc] = "W"
    d.loc[(d[tm_] == d[t0]) & (d[t1] == d[tm_]), tc] = "S"


change(df, "state_crea_start", "state_crea_max", "state_crea_end", "state_crea_change")
change(df, "state_uo_start", "state_uo_max", "state_uo_end", "state_uo_change")
change(df, "state_start", "state_max", "state_end", "state_change")


def det(r):
    if pd.isna(r.state_change):
        if pd.notna(r.state_crea_change) and pd.notna(r.state_uo_change):
            return r.state_crea_change if r.state_crea_change == r.state_uo_change else "S"
        return "S"
    return r.state_change


df["state_change"] = df.apply(det, axis=1)
df = df.merge(tm[["stay_id", "los_saaki"]], on="stay_id").merge(lab, on="stay_id")
df["extent"] = df.state_change.map({"CB": "Full recovery", "PB": "Partial recovery", "W": "Worsening function", "S": "Worsening function"})
df["timing"] = np.where((df.state_change == "CB") & (df.los_saaki <= 48), "Transient", "Persistent")
s16 = {}
for g in (2, 1, 3):
    x = df[df.groupHPD == g]; n = len(x)
    s16[NAME[g]] = {"n_evaluable": n, **{k: [int((x.extent == k).sum()), round(100 * (x.extent == k).mean(), 2)] for k in ["Full recovery", "Partial recovery", "Worsening function"]},
                    **{k: [int((x.timing == k).sum()), round(100 * (x.timing == k).mean(), 2)] for k in ["Transient", "Persistent"]}}
s16["p_extent"] = float(stats.chi2_contingency(pd.crosstab(df.extent, df.groupHPD), correction=False).pvalue)
s16["p_timing"] = float(stats.chi2_contingency(pd.crosstab(df.timing, df.groupHPD), correction=False).pvalue)
res["S16"] = s16
(B / "private").mkdir(exist_ok=True)
df[["stay_id", "extent", "timing", "los_saaki"]].to_csv(B / f"private/recovery_eicu_{which}.csv", index=False)

# ---- Figure 3A daily state composition (R1 step3-2 notebook): time -2..28 (6-h windows), A/D from sk_survival
sv = pd.read_csv(SRV / "03.eICU_SAKI_trajCluster/sk_survival.csv")[["stay_id", "survival_28day", "mortality_28d"]]
sv["survival_168H"] = sv.survival_28day * 4
grid = pd.DataFrame([(i, t) for i in sv.stay_id for t in range(-2, 29)], columns=["stay_id", "time"]).merge(sv, on="stay_id")
grid["survival_state"] = 0
grid.loc[(grid.time >= grid.survival_168H) & (grid.mortality_28d == 0), "survival_state"] = "A"
grid.loc[(grid.time >= grid.survival_168H) & (grid.mortality_28d == 1), "survival_state"] = "D"
kd = pd.read_csv(E / "disease_definition/AKI/eicu_kdigo_stages_based_time.csv")[["stay_id", "time", "aki_stage"]]
t = kd.merge(grid[["stay_id", "time", "survival_state"]], how="right", on=["stay_id", "time"])
t["aki_stage"] = t.aki_stage.astype(object).where(t.aki_stage.notna(), t.survival_state)
t.loc[t.aki_stage == "A", "aki_stage"] = 5; t.loc[t.aki_stage == "D", "aki_stage"] = 4
t = t.merge(lab, on="stay_id")
sel = [0, 1, 5, 9, 13, 17, 21, 25]
fig3a = []
for g in (2, 1, 3):
    for tt in sel:
        x = t[(t.groupHPD == g) & (t.time == tt)].aki_stage.astype(float); n = len(x)
        for s_ in (5, 0, 1, 2, 3, 4):
            c = int((x == s_).sum())
            fig3a.append(dict(group=NAME[g], time=tt, state=int(s_), n_group_time=n, count=c, percent=round(100 * c / n, 2)))
fa = pd.DataFrame(fig3a); fa.to_csv(B / f"out/fig3A_states_eicu_{which}_unsuppressed.csv", index=False)
res["fig3A_note"] = "state codes: 5 discharged alive, 0 no AKI, 1-3 AKI stage, 4 death; time = 6-h window index (0 onset, 1 = D1_1, 5 = D2_1 ... 25 = D7_1)"
(B / f"out/course_eicu_{which}.json").write_text(json.dumps(res, indent=1, default=float))
print(json.dumps({k: v for k, v in res.items() if k != "S15"}, default=float)[:6000])
print(json.dumps(res["S15"], default=float)[:3000])
