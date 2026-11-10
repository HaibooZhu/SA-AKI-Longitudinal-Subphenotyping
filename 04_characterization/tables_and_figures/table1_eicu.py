"""eICU Table 1 columns in the R1 formal layout, for R1 labels (fidelity) and O primary labels.
Logic follows R1 W24/W25 rebuild (table1_comparisons.py), the W22 discharge mapping,
and the eICU course notebook (AKI course = (aki_endtime - first_aki_onset)/24 among first-stage-1 patients).
Only aggregate summaries are written; cells <10 are flagged in a separate suppression column (not hidden here
because these are the manuscript cells; release decision applied in the release copy)."""
import os, sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

SRV = Path(os.environ["SAKI_SOURCE_ROOT"])
E = SRV / "00.data_eicu"
OUT = Path(os.environ["SAKI_EICU_DESCRIPTIVE_DIR"]) / "out"
OLAB = Path(os.environ["SAKI_EICU_UO_DIR"]) / "primary/eicu_O_primary_labels.csv"
which = sys.argv[1]  # R1 | O


def uniq(d, cols, ids):
    d = d[d.stay_id.isin(ids)][["stay_id"] + cols].drop_duplicates()
    assert not d.groupby("stay_id")[cols].nunique(dropna=True).gt(1).any().any(), cols
    return d.groupby("stay_id", as_index=False).first()


surv = pd.read_csv(SRV / "03.eICU_SAKI_trajCluster/sk_survival.csv")[["stay_id", "groupHPD", "mortality_28d", "mortality_7d"]]
if which == "O":
    lab = pd.read_csv(OLAB)
    assert set(lab.stay_id) == set(surv.stay_id) and len(lab) == len(surv)
    surv = surv.drop(columns="groupHPD").merge(lab.rename(columns={"group": "groupHPD"}), on="stay_id", validate="one_to_one")
d = surv.copy(); ids = set(d.stay_id); N = len(d)


def add(s, cols):
    global d
    d = d.merge(uniq(s, cols, ids), on="stay_id", how="left", validate="one_to_one"); assert len(d) == N


add(pd.read_csv(E / "feature_data/df_eicu_basicinfo.csv"), ["age", "gender", "icu_stay_days", "icu_expire_flag", "outtime", "hospital_expire_flag"])
d["male"] = d.gender.map({"M": 1, "F": 0})
add(pd.read_csv(E / "disease_definition/AKI/df_base_crea.csv").rename(columns={"baseline_creatinine": "baseline_Scr"}), ["baseline_Scr"])
st = pd.read_csv(E / "disease_definition/AKI/eicu_sk_first_and_max_stage.csv")
add(st, ["first_aki_onset", "first_aki_stage", "aki_endtime", "aki_endstage", "aki_endtime_H7D", "aki_endstage_H7D", "max_aki_stage", "7day_aki_time"])
d["icu_after"] = (d.outtime - d.first_aki_onset) / 24
d["aki_course_nb"] = np.where(d.first_aki_stage == 1, (d.aki_endtime - d.first_aki_onset) / 24, np.nan)
add(pd.read_csv(E / "disease_definition/AKI/df_peak_discharge.csv"), ["Peak_Scr", "Discharge_Scr"])
add(pd.read_csv(E / "disease_definition/AKI/AKI_diagnose_criteria.csv"), ["AKI_criteria"])
ev = pd.read_csv(E / "disease_definition/AKI/eicu_saki_event_time.csv"); ev["onset_interval"] = ev.aki_onset - ev.sepsis_onset
add(ev, ["onset_interval"])
add(pd.read_csv(E / "treatment/eicu_lifesupport.csv"), ["is_rrt", "is_mv", "is_vaso"])
pt = pd.read_csv(E / "raw/patient.csv", usecols=["patientunitstayid", "hospitaldischargelocation"]).rename(columns={"patientunitstayid": "stay_id"})
add(pt, ["hospitaldischargelocation"])
dmap = {"Home": "Home", "Nursing Home": "Home health care services / Nursing Home", "Rehabilitation": "Rehabilitation",
        "Skilled Nursing Facility": "Nursing Facility", "Other Hospital": "Other hospital", "Death": "Death + Hospice",
        "Other": "Other", "Other External": "Other"}
d["disc"] = d.hospitaldischargelocation.map(dmap)

# AKD candidates (formal R1 definition not recorded in code; reported for fidelity search only)
d["akd_c1_endstage_ne0"] = (d.aki_endstage.fillna(0) != 0).astype(int)
d["akd_c2_endstageH7D_ne0"] = (d.aki_endstage_H7D.fillna(0) != 0).astype(int)
d["akd_c3_course_gt7d"] = ((d.aki_endtime - d.first_aki_onset) > 168).astype(int)
d["akd_c4_7day_aki"] = d["7day_aki_time"].notna().astype(int)
d["akd_c5_courseH7D_ge7d"] = ((d.aki_endtime_H7D - d.first_aki_onset) >= 168).astype(int)

G = {"Overall": d, "RR": d[d.groupHPD == 2], "DR": d[d.groupHPD == 1], "PW": d[d.groupHPD == 3]}


def med(s, fmt):
    s = s.dropna()
    return f"{s.median():{fmt}} [{s.quantile(.25):{fmt}},{s.quantile(.75):{fmt}}]", len(s)


def npct(s, x, denom_avail=True):
    s2 = s.dropna() if denom_avail else s
    n = len(s2); c = int((s2 == x).sum())
    return f"{c} ({100 * c / n:.1f})", c, n


def pval(col, kind):
    dd = d[["groupHPD", col]].dropna()
    if kind == "med":
        return stats.kruskal(*[dd.loc[dd.groupHPD == g, col] for g in (2, 1, 3)]).pvalue
    ct = pd.crosstab(dd[col], dd.groupHPD).reindex(columns=[2, 1, 3], fill_value=0)
    chi = stats.chi2_contingency(ct, correction=False)
    if chi.expected_freq.min() < 5:  # Monte Carlo permutation of the chi-square statistic (scipy 1.12 lacks r x c Fisher)
        rng = np.random.default_rng(20260908); x = dd[col].to_numpy(); g = dd.groupHPD.to_numpy(); obs = chi.statistic; ge = 0
        for _ in range(9999):
            ctp = pd.crosstab(x, rng.permutation(g)); ge += stats.chi2_contingency(ctp, correction=False).statistic >= obs
        return (ge + 1) / 10000
    return chi.pvalue


def pfmt(p):
    return "<0.001" if p < 0.001 else f"{p:.3f}"


rows, small = [], []


def row(label, vals, p=""):
    rows.append({"Characteristic": label, **vals, "P-value": p})


row("Patient number", {g: str(len(x)) for g, x in G.items()})
row("Gender = Male n (%)", {g: npct(x.male, 1)[0] for g, x in G.items()}, pfmt(pval("male", "n")))
row("Age, years (median)", {g: med(x.age, ".0f")[0] for g, x in G.items()}, pfmt(pval("age", "med")))
row("ICU stay, days (median [Q1,Q3])", {g: med(x.icu_stay_days, ".1f")[0] for g, x in G.items()}, pfmt(pval("icu_stay_days", "med")))
row("ICU stay after SA-AKI, days (median [Q1,Q3])", {g: med(x.icu_after, ".1f")[0] for g, x in G.items()}, pfmt(pval("icu_after", "med")))
row("AKI course, days (median [Q1,Q3]) [notebook def: first stage 1, aki_endtime]", {g: med(x.aki_course_nb, ".1f")[0] for g, x in G.items()}, pfmt(pval("aki_course_nb", "med")))
for c in ["akd_c1_endstage_ne0", "akd_c2_endstageH7D_ne0", "akd_c3_course_gt7d", "akd_c4_7day_aki", "akd_c5_courseH7D_ge7d"]:
    row(f"AKD candidate {c} n (%)", {g: npct(x[c], 1)[0] for g, x in G.items()}, pfmt(pval(c, "n")))
row("ICU mortality n (%)", {g: npct(x.icu_expire_flag, 1)[0] for g, x in G.items()}, pfmt(pval("icu_expire_flag", "n")))
row("Hospital mortality n (%)", {g: npct(x.hospital_expire_flag, 1)[0] for g, x in G.items()}, pfmt(pval("hospital_expire_flag", "n")))
row("Hospital discharge location n (%)", {g: "" for g in G}, pfmt(pval("disc", "n")))
for cat in ["Home", "Home health care services / Nursing Home", "Rehabilitation", "Nursing Facility", "Other hospital", "Death + Hospice", "Other"]:
    row(cat, {g: npct(x.disc, cat)[0] for g, x in G.items()})
row("Hours from sepsis to diagnosis (median [Q1,Q3])", {g: med(x.onset_interval, ".0f")[0] for g, x in G.items()}, pfmt(pval("onset_interval", "med")))
row("Baseline Scr, mg/dL (median [Q1,Q3])", {g: med(x.baseline_Scr, ".1f")[0] for g, x in G.items()}, pfmt(pval("baseline_Scr", "med")))
row("Peak Scr, mg/dL (median [Q1,Q3])", {g: med(x.Peak_Scr, ".1f")[0] for g, x in G.items()}, pfmt(pval("Peak_Scr", "med")))
row("Discharge Scr, mg/dL (median [Q1,Q3])", {g: med(x.Discharge_Scr, ".1f")[0] for g, x in G.items()}, pfmt(pval("Discharge_Scr", "med")))
row("AKI diagnostic criteria at SA-AKI diagnosis, n (%)", {g: "" for g in G}, pfmt(pval("AKI_criteria", "n")))
for lab_, v in [("Both", "Both"), ("Creatinine only", "Scr"), ("Urine output only", "Uo")]:
    row(lab_, {g: npct(x.AKI_criteria, v)[0] for g, x in G.items()})
row("First AKI stage, n (%)", {g: "" for g in G}, pfmt(pval("first_aki_stage", "n")))
for s in (1, 2, 3):
    row(str(s), {g: npct(x.first_aki_stage, s)[0] for g, x in G.items()})
for lab_, col in [("Recorded renal replacement therapy, RRT, n (%)", "is_rrt"), ("Recorded mechanical ventilation, MV, n (%)", "is_mv"), ("Recorded vasopressor use, n (%)", "is_vaso")]:
    d[col + "_rec"] = d[col].eq(1).astype(int); G = {"Overall": d, "RR": d[d.groupHPD == 2], "DR": d[d.groupHPD == 1], "PW": d[d.groupHPD == 3]}
    row(lab_, {g: npct(x[col + "_rec"], 1, False)[0] for g, x in G.items()}, pfmt(pval(col + "_rec", "n")))
# max stage (for S11 claim) on the same cohort
row("Peak AKI stage 3 within cohort definition (max_aki_stage==3) n (%)", {g: npct(x.max_aki_stage, 3)[0] for g, x in G.items()}, pfmt(pval("max_aki_stage", "n")))
t = pd.DataFrame(rows)
# small-cell flag: any count < 10 in a count cell
def smallflag(v):
    try:
        return int(str(v).split(" (")[0]) < 10 if "(" in str(v) else False
    except ValueError:
        return False
t["has_cell_lt10"] = t[["Overall", "RR", "DR", "PW"]].apply(lambda r: any(smallflag(v) for v in r), axis=1)
OUT.mkdir(parents=True, exist_ok=True)
t.to_csv(OUT / f"Table1_eicu_{which}.csv", index=False)
print(t.to_string(index=False))
