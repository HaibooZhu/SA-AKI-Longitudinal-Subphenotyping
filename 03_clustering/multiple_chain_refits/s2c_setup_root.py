"""Build a private run layout for summarize_cluster_batch.R (read-only reuse): plans/<batch>/batch_plan.json and
runs/<job> symlinks to the O chain directories. Nothing in the O directories is modified."""
import json, os, sys
os.umask(0o077)
W = os.environ["SAKI_S2C_DIR"].rstrip("/") + "/"
O = os.environ["SAKI_EICU_UO_DIR"].rstrip("/") + "/cluster/"
root = W + "cluster_root/"
os.makedirs(root + "plans", exist_ok=True); os.makedirs(root + "runs", exist_ok=True)
if not os.path.exists(W + "R_libs_443"):
    os.symlink(os.environ["SAKI_R_LIBS"], W + "R_libs_443")
batch, scen, prof = sys.argv[1], sys.argv[2], sys.argv[3]
spec = O + f"plans/eicu__{scen}__K3.json"
jobs = []
for c in range(1, 9):
    name = f"eicu__{scen}__K3__c{c}__{prof}__O01"
    src = O + "runs/" + name
    dst = root + "runs/" + name
    if not os.path.islink(dst):
        os.symlink(src, dst)
    jobs.append(dict(name=name, spec=spec, chain=c, profile=prof, cohort="eicu", scenario=scen, K=3))
os.makedirs(root + "plans/" + batch, exist_ok=True)
json.dump(dict(batch_name=batch, mode=prof, jobs=jobs, note="S2C: summary of the O chains with summarize_cluster_batch.R (read-only)."),
          open(root + f"plans/{batch}/batch_plan.json", "w"), indent=1)
print("ok", batch, len(jobs))
