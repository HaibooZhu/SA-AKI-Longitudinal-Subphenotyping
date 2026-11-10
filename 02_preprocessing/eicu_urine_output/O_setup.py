"""eICU K3 on the R1 original input with only the zero-filled urine output set to missing.
Historical merged eICU UO had no zero values (07 input trace), and all 14,400 zero UO windows in the R1
matrix were attributed to zero filling (code cell 25). So: urineoutput == 0 -> NA; nothing else changes.
Prints aggregates only."""
import csv, hashlib, json, os, sys
os.umask(0o077)
CL = os.environ["SAKI_CLUSTER_ROOT"]
SRC = f"{CL}/inputs/eicu__r1_original.csv"
SRC_SHA = "5b8f41b88ada47ed1ec37dbc8eb95b0d835d9be65e128dfc2b8d77cf671c40d9"
TOP = os.environ["SAKI_EICU_UO_DIR"]
ROOT = f"{TOP}/cluster"
def sha(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()
assert sha(SRC) == SRC_SHA
os.makedirs(f"{ROOT}/inputs", exist_ok=True); os.makedirs(f"{ROOT}/plans", exist_ok=True)
if not os.path.exists(f"{TOP}/R_libs_443"):
    os.symlink(os.environ["SAKI_R_LIBS"], f"{TOP}/R_libs_443")
dst = f"{ROOT}/inputs/eicu__r1_original_uo_na.csv"
with open(SRC, newline="") as f:
    rd = csv.reader(f); hdr = next(rd); rows = list(rd)
iu = hdr.index("urineoutput"); isid = hdr.index("stay_id")
changed, people, uo_na_before = 0, set(), 0
for r in rows:
    v = r[iu]
    if v in ("", "NA"):
        uo_na_before += 1; continue
    if float(v) == 0.0:
        r[iu] = "NA"; changed += 1; people.add(r[isid])
with open(dst, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(hdr); w.writerows(rows)
# verify only urineoutput changed
with open(SRC, newline="") as a, open(dst, newline="") as b:
    ra, rb = csv.reader(a), csv.reader(b); next(ra); next(rb); other_diff = 0; n = 0
    for x, y in zip(ra, rb):
        n += 1
        other_diff += sum(1 for i in range(len(hdr)) if i != iu and x[i] != y[i])
plan_src = json.load(open(f"{CL}/plans/base02/eicu__r1_original__K3.json"))
plan = dict(plan_src)
plan.update(scenario="r1_original_uo_na", path=dst, sha256=sha(dst), run_tag="O01", postprocess_semaphore=False,
            note="R1 original eICU input; only zero-filled urine output (all UO zeros) set to NA. Everything else as r1_original.",
            observed_counts={**plan_src["observed_counts"], "urineoutput": len(rows) - changed - uo_na_before})
json.dump(plan, open(f"{ROOT}/plans/eicu__r1_original_uo_na__K3.json", "w"), indent=2)
rec = dict(source=SRC, source_sha256=SRC_SHA, header=hdr, rows=len(rows), uo_set_to_na=changed,
           admissions_affected=len(people), uo_missing_before=uo_na_before, other_cells_changed=other_diff,
           rows_compared=n, expected_zero_filled_from_trace=14400, expected_admissions_from_trace=1341,
           matches_trace=(changed == 14400 and len(people) == 1341), output_sha256=plan["sha256"],
           plan=f"{ROOT}/plans/eicu__r1_original_uo_na__K3.json")
json.dump(rec, open(f"{TOP}/O_input_receipt.json", "w"), indent=1)
print(json.dumps({k: rec[k] for k in ("header", "rows", "uo_set_to_na", "admissions_affected", "uo_missing_before",
                                      "other_cells_changed", "matches_trace")}))
