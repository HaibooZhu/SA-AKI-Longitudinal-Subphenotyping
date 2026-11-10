"""Recovery summaries (Figure 3B / Table S16) replicating step3_组间描述-4_预后_renal_recovery-v2.ipynb per cohort,
then excluding admissions discharged alive from the ICU within 24 h / 48 h of SA-AKI onset. Aggregates only."""
import os, sys, json
os.umask(0o077)
sys.path.insert(0, os.path.dirname(__file__))
from c3_common import *
CFG = {"mimic": dict(first="00.data_mimic/disease_definition/AKI/sk_first_and_max_stage.csv",
                     stage="00.data_mimic/disease_definition/AKI/kdigo_stages_based_time.csv", end="aki_endstage_H7D", dt=True, need2=False,
                     r1="01.MIMICIV_SAKI_trajCluster/result/MIMIC_renal_recovery_{}.csv"),
       "aumc": dict(first="00.data_aumc/disease_definition/AKI/aumc_first_and_max_stage.csv",
                    stage="00.data_aumc/disease_definition/AKI/aumc_kdigo_stages_based_time.csv", end="aki_endstage", dt=False, need2=False,
                    r1="02.AUMCdb_SAKI_trajCluster/result/AUMCdb_renal_recovery_{}.csv"),
       "eicu": dict(first="00.data_eicu/disease_definition/AKI/eicu_sk_first_and_max_stage.csv",
                    stage="00.data_eicu/disease_definition/AKI/eicu_kdigo_stages_based_time.csv", end="aki_endstage", dt=False, need2=True,
                    r1="03.eICU_SAKI_trajCluster/result/eICU_renal_recovery_{}.csv")}

def per_stay(co, ids):
    c = CFG[co]
    T = pd.read_csv(S + c["first"])
    if c["dt"]:
        for k in ["first_aki_onset", "aki_endtime"]:
            T[k] = pd.to_datetime(T[k])
        T["los_saaki"] = (T.aki_endtime - T.first_aki_onset) / np.timedelta64(1, "h")
    else:
        T["los_saaki"] = (T.aki_endtime - T.first_aki_onset) / 1
    T = T[["stay_id", "los_saaki", c["end"]]].rename(columns={c["end"]: "state_end"})
    G = pd.read_csv(S + c["stage"])
    G = G[G.time >= 0]; G = G[G.stay_id.isin(ids)]
    if c["need2"]:
        G = G[G.stay_id.isin(G[G.time >= 2].stay_id.unique())]
    rows, skipped = [], 0
    for sid, j in G.groupby("stay_id", sort=False):
        z = j[j.time == 0]
        if len(j) < 3 or z.empty:
            skipped += 1; continue
        r = [sid]
        for ss in ["aki_stage_creat", "aki_stage_uo", "aki_stage"]:
            v = j[ss].tolist(); r += [z[ss].tolist()[0], sorted(v[1:-1])[-1], v[-1]]
        rows.append(r)
    D = pd.DataFrame(rows, columns=["stay_id", "c0", "cm", "c1", "u0", "um", "u1", "state_start", "state_max", "_end_raw"])
    D = D.merge(T, on="stay_id", how="left")
    def change(t0, tm, t1):
        ch = pd.Series(np.nan, index=D.index, dtype=object)
        ch[(tm >= t0) & (tm >= t1) & (t1 == 0)] = "CB"
        ch[(tm >= t0) & (tm >= t1) & (t1 != 0)] = "PB"
        ch[(tm <= t0) & (t1 <= tm) & (t1 != 0)] = "PB"
        ch[(tm <= t0) & (t1 <= tm) & (t1 == 0)] = "CB"
        ch[(tm >= t0) & (t1 >= tm)] = "W"
        ch[(tm == t0) & (t1 == tm)] = "S"
        return ch
    D["change"] = change(D.state_start, D.state_max, D.state_end)
    if co == "eicu":   # eICU notebook cell 11: fallback when the overall change is undefined
        cc, uc = change(D.c0, D.cm, D.c1), change(D.u0, D.um, D.u1)
        fb = np.where(cc.notna() & uc.notna() & (cc == uc), cc, "S")
        D["change"] = np.where(D.change.isna(), fb, D.change)
    D["extent"] = D.change.map({"CB": "Full renal recovery", "PB": "Partial renal recovery", "W": "Worsening renal function", "S": "Worsening renal function"})
    D["timing"] = np.where((D.change == "CB") & (D.los_saaki <= 48), "Transient AKI", np.where(D.change.notna(), "Persistent AKI", None))
    return D, skipped

def summarize(D, L, col, co=None):
    X = D.merge(L, on="stay_id", how="inner")
    # eICU notebook cells 25/29: denominator = labelled stays with stage data; MIMIC/AUMC: all labelled stays
    cnt_all = X.group.value_counts() if co == "eicu" else L.group.value_counts()
    out = []
    for g in (1, 2, 3):
        for cat, n in X[X.group == g][col].value_counts().items():
            out.append(dict(group=NAME[g], category=cat, n=int(n), denom=int(cnt_all.get(g, 0)), pct=round(100 * n / cnt_all.get(g, 1), 2)))
    return pd.DataFrame(out)

res, meta = [], {}
for co in ["mimic", "aumc", "eicu"]:
    M = events(co)
    L = M[["stay_id", "group"]]
    D, skipped = per_stay(co, L.stay_id.tolist())
    meta[co] = dict(n=len(L), stays_with_stage_data=len(D), stays_skipped_short=skipped)
    for tag, keep in [("all", np.ones(len(M), bool)),
                      ("excl_icu_exit_alive_24h", ~((M.icu_death == 0) & (M.icu_out_h <= 24))),
                      ("excl_icu_exit_alive_48h", ~((M.icu_death == 0) & (M.icu_out_h <= 48)))]:
        Lk = L[keep.to_numpy() if hasattr(keep, "to_numpy") else keep]
        meta[co][f"excluded_{tag}"] = int(len(L) - len(Lk))
        meta[co][f"excluded_by_group_{tag}"] = {NAME[g]: int((L.group == g).sum() - (Lk.group == g).sum()) for g in (1, 2, 3)}
        for col in ["extent", "timing"]:
            s = summarize(D, Lk, col, co); s["cohort"] = co; s["scenario"] = tag; s["measure"] = col; res.append(s)
    if co == "eicu":  # replication check with the R1 eICU labels against the archived R1 result
        L1 = pd.read_csv(R + "r1_reference_01/eicu_labels.csv")[["stay_id", "group"]]
        D1, _ = per_stay(co, L1.stay_id.tolist())
        for col in ["extent", "timing"]:
            s = summarize(D1, L1, col, co); s["cohort"] = co; s["scenario"] = "all_R1labels"; s["measure"] = col; res.append(s)
out = pd.concat(res, ignore_index=True)
out.to_csv(W + "private/recovery_all_cells.csv", index=False)
# replication vs archived R1 aggregates
rep = {}
for co in ["mimic", "aumc", "eicu"]:
    for col, f in [("extent", "extent"), ("timing", "time")]:
        A = pd.read_csv(S + CFG[co]["r1"].format(f))
        rep[f"{co}_{col}"] = A.to_dict("list")
json.dump(dict(meta=meta, r1_archived=rep), open(W + "private/recovery_meta.json", "w"), indent=1, default=str)
print(json.dumps(meta))
