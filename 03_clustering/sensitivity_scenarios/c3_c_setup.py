"""(c) MIMIC R1 original clustering input with windows starting at/after the recorded in-hospital death time removed.
Window start = saki_onset + (time<0 ? 6*time : 6*(time-1)) h (same convention as the O-trunc ICU-exit rule).
Expected 165 windows / 53 admissions. Prints aggregates only."""
import csv, hashlib, json, os
os.umask(0o077)
import pandas as pd, numpy as np
CL = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/"; S = os.environ["SAKI_SOURCE_ROOT"].rstrip("/") + "/"
W = os.environ["SAKI_EARLY_EVENTS_DIR"].rstrip("/") + "/"
SRC = CL + "inputs/mimic__r1_original.csv"
plan0 = json.load(open(CL + "plans/base02/mimic__r1_original__K3.json"))
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
assert sha(SRC) == plan0["sha256"]
os.makedirs(W + "cluster/inputs", exist_ok=True); os.makedirs(W + "cluster/plans", exist_ok=True)
if not os.path.exists(W + "R_libs_443"):
    os.symlink(os.environ["SAKI_R_LIBS"], W + "R_libs_443")
X = pd.read_csv(SRC, dtype=str, keep_default_na=False)
E = pd.read_csv(S + "00.data_mimic/disease_definition/AKI/sk_event_time.csv")[["stay_id", "saki_onset"]]
B = pd.read_csv(S + "00.data_mimic/feature_data/df_mimic_basicinfo.csv", low_memory=False).drop_duplicates("stay_id")[["stay_id", "deathtime"]]
sid = X.stay_id.astype(float).astype(int); t = X.time.astype(float)
M = pd.DataFrame({"stay_id": sid, "t": t}).merge(E, on="stay_id", how="left").merge(B, on="stay_id", how="left")
assert len(M) == len(X)
start = pd.to_datetime(M.saki_onset) + pd.to_timedelta(np.where(M.t < 0, 6 * M.t, 6 * (M.t - 1)), unit="h")
drop = (start >= pd.to_datetime(M.deathtime)).fillna(False).to_numpy()
K = X.loc[~drop]
dst = W + "cluster/inputs/mimic__r1_original_deathtrunc.csv"
K.to_csv(dst, index=False, lineterminator="\n")
feats = plan0["features"]
plan = dict(plan0)
plan.update(scenario="r1_original_deathtrunc", path=dst, sha256=sha(dst), rows=len(K), admissions=int(K.stay_id.nunique()),
            observed_counts={f: int((K[f] != "").sum() - (K[f] == "NA").sum()) for f in feats},
            run_tag="C301", postprocess_semaphore=False,
            note="R1 original MIMIC input; windows starting at/after recorded in-hospital death time removed.")
json.dump(plan, open(W + "cluster/plans/mimic__r1_original_deathtrunc__K3.json", "w"), indent=2)
rec = dict(source=SRC, source_sha256=plan0["sha256"], rows_before=len(X), rows_dropped=int(drop.sum()),
           admissions_with_dropped_rows=int(M.loc[drop, "stay_id"].nunique()), rows_after=len(K),
           admissions_before=int(X.stay_id.nunique()), admissions_after=plan["admissions"],
           expected=dict(rows=165, admissions=53), matches=(int(drop.sum()) == 165 and int(M.loc[drop, "stay_id"].nunique()) == 53),
           output_sha256=plan["sha256"], observed_counts_after=plan["observed_counts"])
pd.DataFrame({"stay_id": sorted(M.loc[drop, "stay_id"].unique())}).to_csv(W + "private/deathtrunc_affected_ids_mimic.csv", index=False)
json.dump(rec, open(W + "C3c_input_receipt.json", "w"), indent=1)
print(json.dumps(rec))
