"""Figure 2 aggregates (R1 computations as in the R1 Figure 2 aggregate export:
07.kidney_frequency_trajectory, 02 heatmap with MaxMin(-1,1) within dataset, 03.sofa v2) and Table S14 eICU daily means
(02.other_feature/01.table_for_other_features), with MIMIC/AUMC on R1 labels and eICU on R1 (fidelity) or O labels.
eICU urine output in the O version: windows that were zero-filled (missing in the O clustering input) are set to missing
before any mean (documented values only). Release: a mean is written only if >=10 admissions contribute (admission =
patient in these cohorts' 1-row-per-stay label files); otherwise NaN. No counts or patient rows are written."""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn import preprocessing

CL = Path(os.environ["SAKI_CLUSTER_ROOT"])
SRV = Path(os.environ["SAKI_SOURCE_ROOT"])
B = Path(os.environ["SAKI_EICU_DESCRIPTIVE_DIR"])
OIN = Path(os.environ["SAKI_EICU_UO_DIR"]) / "cluster/inputs/eicu__r1_original_uo_na.csv"
OLAB = Path(os.environ["SAKI_EICU_UO_DIR"]) / "primary/eicu_O_primary_labels.csv"
which = sys.argv[1]
OUT = B / f"out/fig2_{which}"; OUT.mkdir(parents=True, exist_ok=True)
DS = {"mimic": "mimic", "aumcdb": "aumc", "eicu": "eicu"}
labs = {k: pd.read_csv(CL / f"r1_reference_01/{v}_labels.csv").rename(columns={"group": "groupHPD"}) for k, v in DS.items()}
if which == "O":
    labs["eicu"] = pd.read_csv(OLAB).rename(columns={"group": "groupHPD"})
uo_mask = pd.read_csv(OIN, usecols=["stay_id", "time", "urineoutput"])
uo_mask["undoc"] = uo_mask.urineoutput.isna(); uo_mask = uo_mask[["stay_id", "time", "undoc"]]
audit = {"which": which, "uo_undocumented_windows_in_mask": int(uo_mask.undoc.sum())}


def relabel(df, dscol="dataset", dsmap=None):
    """Replace groupHPD with the chosen labels per dataset; check R1 label identity for the R1 run."""
    out = []
    for k, lab in labs.items():
        key = dsmap[k] if dsmap else k
        sub = df[df[dscol] == key].drop(columns="groupHPD", errors="ignore")
        if which == "R1" and "groupHPD" in df.columns:
            chk = df.loc[df[dscol] == key, ["stay_id", "groupHPD"]].drop_duplicates().merge(lab, on="stay_id", suffixes=("_f", ""))
            audit[f"label_identity_{key}"] = float((chk.groupHPD_f == chk.groupHPD).mean())
        sub = sub.merge(lab, on="stay_id", how="inner"); out.append(sub)
    return pd.concat(out)


def mask_uo(df, col="urineoutput"):
    if which != "O":
        return df
    e = df[df.dataset.isin(["eicu", 3])].merge(uo_mask, on=["stay_id", "time"], how="left")
    audit[f"uo_mask_matched_{col}"] = int(e.undoc.notna().sum()); audit[f"uo_set_na_{col}"] = int(e.undoc.fillna(False).sum())
    e.loc[e.undoc.fillna(False).astype(bool), col] = np.nan
    return pd.concat([df[~df.dataset.isin(["eicu", 3])], e.drop(columns="undoc")])


def gmean(df, keys, cols):
    df = df.reset_index(drop=True)
    m = df.groupby(keys)[cols].mean()
    nn = df[keys + ["stay_id"]].copy()
    for c in cols:
        nn[c] = df[c].notna()
    n = nn.groupby(keys + ["stay_id"])[cols].any().groupby(level=list(range(len(keys)))).sum()
    return m.where(n >= 10), n


# ---- A
A = [dict(dataset=k, group=int(g), count=int(c), count_all=len(lab), percent=round(100 * c / len(lab), 1))
     for k, lab in labs.items() for g, c in lab.groupHPD.value_counts().sort_index().items()]
pd.DataFrame(A).to_csv(OUT / "fig2A_frequency_R1coding.csv", index=False)

# ---- B (07.kidney_frequency_trajectory)
FEA = {"mimic": "01.MIMICIV_SAKI_trajCluster/sk_feature_timescale_Fb2.csv", "aumcdb": "02.AUMCdb_SAKI_trajCluster/sk_feature_timescale_Fb2_aumc.csv",
       "eicu": "03.eICU_SAKI_trajCluster/sk_feature_timescale_Fb2_eicu.csv"}
tr = []
for k, f in FEA.items():
    d = pd.read_csv(SRV / f, usecols=["stay_id", "time", "creatinine", "urineoutput"])
    d = d[d.time.isin([-2, -1, 1, 5, 9, 13, 17, 21, 25])].merge(labs[k], on="stay_id"); d["dataset"] = k
    if k == "eicu":
        z = d.merge(uo_mask, on=["stay_id", "time"], how="left"); audit["fig2B_eicu_zero_uo_where_undoc"] = float((z.loc[z.undoc == True, "urineoutput"] == 0).mean()) if (z.undoc == True).any() else None
        d = mask_uo(d)
    m, n = gmean(d, ["groupHPD", "time"], ["creatinine", "urineoutput"])
    tr.append(m.reset_index().rename(columns={"groupHPD": "group"}).assign(dataset=k))
pd.concat(tr).to_csv(OUT / "fig2B_kidney_trajectory_R1coding.csv", index=False)

# ---- C (heatmap; R1 merged 6-h file; MaxMin within dataset)
SEL = ['Temperature', 'MBP', 'DBP', 'SBP', 'pH', 'Bicarbonate', 'Base Excess', 'Pco2', 'Calcium', 'Sodium', 'Urine Output', 'Creatinine',
       'Scr/bScr', 'Potassium', 'Bilirubin', 'Respiratory Rate', 'Heart Rate', 'Aniongap', 'Lactate', 'WBC', 'Glucose', 'Fio2', 'Po2', 'Spo2',
       'Chloride', 'Hemoglobin', 'Hematocrit']
REN = {'temperature': 'Temperature', 'mbp': 'MBP', 'dbp': 'DBP', 'sbp': 'SBP', 'ph': 'pH', 'bicarbonate': 'Bicarbonate', 'baseexcess': 'Base Excess',
       'pco2': 'Pco2', 'calcium': 'Calcium', 'sodium': 'Sodium', 'urineoutput': 'Urine Output', 'creatinine': 'Creatinine', 'potassium': 'Potassium',
       'bilirubin': 'Bilirubin', 'resp_rate': 'Respiratory Rate', 'heart_rate': 'Heart Rate', 'aniongap': 'Aniongap', 'lactate': 'Lactate',
       'wbc': 'WBC', 'glucose': 'Glucose', 'fio2': 'Fio2', 'po2': 'Po2', 'spo2': 'Spo2', 'chloride': 'Chloride', 'hemoglobin': 'Hemoglobin',
       'hematocrit': 'Hematocrit', "crea_divide_basecrea": "Scr/bScr"}
df = pd.read_csv(SRV / "04.other_feature_in_three_dataset/00.data_merge/df_saki_timeseries_feature.csv")
df = relabel(df, dsmap={"mimic": "mimic", "aumcdb": "aumcdb", "eicu": "eicu"})
df = mask_uo(df)
df = df.rename(columns=REN); df = df[df.time.isin([-2, -1] + list(range(1, 29)))]
g, n = gmean(df, ["dataset", "groupHPD", "time"], SEL)
g = g.reset_index(); parts = []
for co, sub in g.groupby("dataset"):
    sub = sub.copy(); sc = preprocessing.MinMaxScaler(feature_range=(-1, 1))
    sub[SEL] = sc.fit_transform(sub[SEL]); parts.append(sub)
h = pd.concat(parts).rename(columns={"groupHPD": "group"}).melt(["dataset", "group", "time"], var_name="feature")
h.to_csv(OUT / "fig2C_heatmap_maxmin_R1coding.csv", index=False)
g.rename(columns={"groupHPD": "group"}).to_csv(OUT / "fig2C_unscaled_means_R1coding.csv", index=False)

# ---- D (SOFA, R1 df_sofa_merge.csv; stackplot v2 section)
s = pd.read_csv(SRV / "04.other_feature_in_three_dataset/03.sofa_feature/df_sofa_merge.csv")
audit["sofa_datasets"] = sorted(map(str, s.dataset.unique()))
dsmap = {"mimic": "mimic", "aumcdb": "aumcdb", "eicu": "eicu"}
if set(s.dataset.unique()) == {1, 2, 3}:
    dsmap = {"mimic": 1, "aumcdb": 2, "eicu": 3}
s = relabel(s, dsmap=dsmap)
s = s[s.time.isin([-2, -1] + list(range(1, 28)))]
cols = ["renal_sofa", "cardiovascular_sofa", "respiration_sofa", "liver_sofa", "coagulation_sofa", "cns_sofa", "sofa"]
m, n = gmean(s, ["dataset", "groupHPD", "time"], cols)
m.reset_index().rename(columns={"groupHPD": "group"}).to_csv(OUT / "fig2D_sofa_R1coding.csv", index=False)

# ---- Table S14 eICU (01.table_for_other_features: day map, stay-day mean, UO stay-day sum, then group-day mean)
a = pd.read_csv(SRV / "04.other_feature_in_three_dataset/00.data_merge/df_saki_timeseries_feature_all.csv")
a = a[a.dataset == "eicu"].copy()
a = relabel(a, dsmap={"mimic": "mimic", "aumcdb": "aumcdb", "eicu": "eicu"}) if False else a.drop(columns="groupHPD").merge(labs["eicu"], on="stay_id")
a = a.loc[:, ~a.columns.duplicated()]
tl = [-2, -1] + list(range(1, 29)); a = a[a.time.isin(tl)]
dmap = {-2: -1, -1: -1, **{t: (t - 1) // 4 + 1 for t in range(1, 29)}}
a["dataset"] = "eicu"
a_raw = a.copy()
a = mask_uo(a)  # O: undocumented windows -> NaN
a["day"] = a.time.map(dmap)
num = [c for c in a.columns if c not in ("stay_id", "time", "dataset", "groupHPD", "day") and pd.api.types.is_numeric_dtype(a[c])]
sd = a.groupby(["stay_id", "day"])[num].mean()  # R1 S14 urine output equals the stay-day mean of 6-h windows (verified)
sd = sd.reset_index().merge(labs["eicu"], on="stay_id")
m, n = gmean(sd, ["groupHPD", "day"], [c for c in sd.columns if c not in ("stay_id", "day", "groupHPD")])
m = m.round(2)
S14 = m.T
S14.columns = [f"{ {1: 'DR', 2: 'RR', 3: 'PW'}[g]}_day{d}" for g, d in S14.columns]
S14.to_csv(OUT / "tableS14_eicu_daily_means.csv")
(OUT / "audit.json").write_text(json.dumps(audit, indent=1, default=str))
print(json.dumps(audit, default=str))
for f in ["wbc", "urineoutput", "creatinine"]:
    if f in S14.index: print(f, S14.loc[f].to_dict())
