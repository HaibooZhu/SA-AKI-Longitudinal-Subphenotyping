"""O-trunc: O input (R1 eICU input with zero-filled UO set to NA) further truncated at ICU exit.
Post-exit windows defined exactly as in the 10/18 input trace: window start = saki_onset + (time<0 ? 6*time : 6*(time-1))
hours; post-exit if window start >= event-table outtime. Expected 9,171 rows / 928 admissions. Aggregates only."""
import csv, hashlib, json, os
os.umask(0o077)
TOP = os.environ["SAKI_EICU_UO_DIR"]
SRC = f"{TOP}/cluster/inputs/eicu__r1_original_uo_na.csv"
EV = os.path.join(os.environ["SAKI_SOURCE_ROOT"], "00.data_eicu/disease_definition/AKI/eicu_saki_event_time.csv")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
rec0 = json.load(open(f"{TOP}/O_input_receipt.json")); assert sha(SRC) == rec0["output_sha256"]
ev = {}
with open(EV) as f:
    for r in csv.DictReader(f):
        if r["saki_onset"] in ("", "NA") or r["outtime"] in ("", "NA"): continue
        ev[int(float(r["stay_id"]))] = (float(r["saki_onset"]), float(r["outtime"]))
with open(SRC, newline="") as f:
    rd = csv.reader(f); hdr = next(rd); rows = list(rd)
isid, it = hdr.index("stay_id"), hdr.index("time")
keep, drop, people_drop, missing_ev = [], 0, set(), 0
for r in rows:
    s = int(float(r[isid])); t = float(r[it])
    if s not in ev: missing_ev += 1; keep.append(r); continue
    on, out = ev[s]
    start = on + (t * 6 if t < 0 else (t - 1) * 6)
    if start >= out: drop += 1; people_drop.add(s)
    else: keep.append(r)
dst = f"{TOP}/cluster/inputs/eicu__r1_original_uo_na_icutrunc.csv"
with open(dst, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(hdr); w.writerows(keep)
adm_after = len({r[isid] for r in keep})
plan = json.load(open(f"{TOP}/cluster/plans/eicu__r1_original_uo_na__K3.json"))
iu = hdr.index("urineoutput")
plan.update(scenario="r1_original_uo_na_icutrunc", path=dst, sha256=sha(dst), rows=len(keep), admissions=adm_after,
            note="O-trunc: O input with windows starting at/after ICU exit removed (10/18 trace definition).",
            observed_counts={h: sum(1 for r in keep if r[hdr.index(h)] not in ("", "NA")) for h in hdr[2:]})
json.dump(plan, open(f"{TOP}/cluster/plans/eicu__r1_original_uo_na_icutrunc__K3.json", "w"), indent=2)
rec = dict(source=SRC, event_table=EV, event_table_sha256=sha(EV), rows_before=len(rows), rows_dropped=drop,
           admissions_with_dropped_rows=len(people_drop), rows_after=len(keep), admissions_after=adm_after,
           stays_missing_event_row=missing_ev, expected_from_trace=dict(rows=9171, admissions=928),
           matches_trace=(drop == 9171 and len(people_drop) == 928), observed_counts_after=plan["observed_counts"],
           output_sha256=plan["sha256"])
json.dump(rec, open(f"{TOP}/O_trunc_input_receipt.json", "w"), indent=1)
print(json.dumps(rec))
