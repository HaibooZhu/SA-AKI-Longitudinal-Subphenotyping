"""C3 sensitivity: shared loaders. All times in hours relative to SA-AKI onset."""
import os
import pandas as pd, numpy as np
S = os.environ["SAKI_SOURCE_ROOT"].rstrip("/") + "/"
R = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/"
W = os.environ["SAKI_EARLY_EVENTS_DIR"].rstrip("/") + "/"
LAB = {"mimic": R + "r1_reference_01/mimic_labels.csv",
       "aumc": R + "r1_reference_01/aumc_labels.csv",
       "eicu": os.environ["SAKI_EICU_UO_DIR"].rstrip("/") + "/primary/eicu_O_primary_labels.csv"}
EV = {"mimic": "00.data_mimic/disease_definition/AKI/sk_event_time.csv",
      "eicu": "00.data_eicu/disease_definition/AKI/eicu_saki_event_time.csv",
      "aumc": "00.data_aumc/disease_definition/AKI/aumcdb_sk_event_time.csv"}
BI = {"mimic": "00.data_mimic/feature_data/df_mimic_basicinfo.csv",
      "eicu": "00.data_eicu/feature_data/df_eicu_basicinfo.csv",
      "aumc": "00.data_aumc/feature_data/df_aumc_basicinfo.csv"}
RRT = {"mimic": "00.data_mimic/treatment/lifesupport.csv",
       "eicu": "00.data_eicu/treatment/eicu_lifesupport.csv",
       "aumc": "00.data_aumc/treatment/aumcdb_lifesupport.csv"}
NAME = {1: "DR", 2: "RR", 3: "PW"}

def labels(co):
    L = pd.read_csv(LAB[co])[["stay_id", "group"]].drop_duplicates()
    assert not L.stay_id.duplicated().any()
    return L

def events(co):
    """stay_id, group, icu_out_h, icu_death, death_h (NaN if no recorded death), is_rrt (1 documented, else 0)."""
    L = labels(co)
    E = pd.read_csv(S + EV[co]); E = E[E.stay_id.isin(L.stay_id)].drop_duplicates("stay_id")
    B = pd.read_csv(S + BI[co], low_memory=False); B = B[B.stay_id.isin(L.stay_id)].drop_duplicates("stay_id")
    if co == "mimic":
        for c in ["outtime", "saki_onset"]:
            E[c] = pd.to_datetime(E[c])
        M = E.merge(B[["stay_id", "deathtime", "icu_expire_flag"]], on="stay_id", how="left")
        M["icu_out_h"] = (M.outtime - M.saki_onset) / np.timedelta64(1, "h")
        M["death_h"] = (pd.to_datetime(M.deathtime) - M.saki_onset) / np.timedelta64(1, "h")
    elif co == "aumc":
        M = E.merge(B[["stay_id", "deathtime", "icu_expire_flag"]], on="stay_id", how="left")
        M["icu_out_h"] = M.outtime - M.saki_onset
        M["death_h"] = M.deathtime - M.saki_onset          # date resolution in AUMC
    else:
        M = E.merge(B[["stay_id", "icu_expire_flag", "hospital_expire_flag"]], on="stay_id", how="left")
        M["icu_out_h"] = M.outtime - M.saki_onset
        dt = np.where(M.icu_expire_flag == 1, M.outtime, np.where(M.hospital_expire_flag == 1, M.dischtime, np.nan))
        M["death_h"] = dt - M.saki_onset
    M["icu_death"] = (M.icu_expire_flag == 1).astype(int)
    X = pd.read_csv(S + RRT[co])[["stay_id", "is_rrt"]]
    X = X[X.stay_id.isin(L.stay_id)].drop_duplicates("stay_id")
    M = M.merge(X, on="stay_id", how="left")
    M["is_rrt"] = (M.is_rrt == 1).astype(int)
    M = L.merge(M[["stay_id", "icu_out_h", "icu_death", "death_h", "is_rrt"]], on="stay_id", how="left")
    assert len(M) == len(L)
    return M

def sup(n):
    return "<10" if 0 < n < 10 else str(int(n))
