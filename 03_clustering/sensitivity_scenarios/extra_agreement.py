"""Extra aggregates for Tables S8 / S9B. Aggregates only; no identifiers."""
import csv, itertools, json, os
import numpy as np
os.umask(0o077)
CL = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/"
UO = os.environ["SAKI_EICU_UO_DIR"].rstrip("/") + "/"
C3 = os.environ["SAKI_EARLY_EVENTS_DIR"].rstrip("/") + "/"
W = os.environ["SAKI_S2C_DIR"].rstrip("/") + "/extra/"
try:
    from sklearn.metrics import normalized_mutual_info_score as _nmi, adjusted_rand_score as _ari
    SK = True
except Exception:
    SK = False

def lab(p):
    with open(p) as f:
        return {int(float(r["stay_id"])): int(float(r["group"])) for r in csv.DictReader(f)}

def ent(c):
    p = c / c.sum(); p = p[p > 0]; return -(p * np.log(p)).sum()

def nmi(x, y):
    if SK: return _nmi(x, y, average_method="arithmetic")
    ux, uy = np.unique(x), np.unique(y)
    t = np.array([[np.sum((x == i) & (y == j)) for j in uy] for i in ux], float); N = t.sum()
    pij = t / N; pi = pij.sum(1, keepdims=True); pj = pij.sum(0, keepdims=True)
    nz = pij > 0; mi = (pij[nz] * np.log(pij[nz] / (pi @ pj)[nz])).sum()
    return mi / ((ent(t.sum(1)) + ent(t.sum(0))) / 2)

def ari(x, y):
    if SK: return _ari(x, y)
    ux, uy = np.unique(x), np.unique(y)
    t = np.array([[np.sum((x == i) & (y == j)) for j in uy] for i in ux]); c2 = lambda q: q * (q - 1) / 2
    s = sum(c2(v) for v in t.ravel()); sa = sum(c2(v) for v in t.sum(1)); sb = sum(c2(v) for v in t.sum(0))
    e = sa * sb / c2(t.sum()); return (s - e) / (0.5 * (sa + sb) - e)

def compare(a, b):
    ids = sorted(set(a) & set(b)); best = None
    for p in itertools.permutations([1, 2, 3]):
        m = {k + 1: p[k] for k in range(3)}; sc = sum(m[a[i]] == b[i] for i in ids)
        if best is None or sc > best[0]: best = (sc, m)
    x = np.array([best[1][a[i]] for i in ids]); y = np.array([b[i] for i in ids])
    return dict(n=len(ids), agree=round(100 * best[0] / len(ids), 2), ARI=round(ari(x, y), 3), NMI=round(nmi(x, y), 3), map=best[1], x=x)

NAME = {1: "DR", 2: "RR", 3: "PW"}
r1e = lab(CL + "r1_reference_01/eicu_labels.csv")
r1m = lab(CL + "r1_reference_01/mimic_labels.csv")
prim = lab(UO + "primary/eicu_O_primary_labels.csv")
out = {"sklearn": SK}
# 1. O primary vs R1
c = compare(prim, r1e); mp = json.load(open(W + "run_metrics_O_primary.json"))
mv = next(iter(mp.values()))
out["1_O_primary_vs_R1"] = dict(n=c["n"], O_sizes_RR_DR_PW=[sum(1 for v in prim.values() if v == g) for g in (2, 1, 3)],
                                agreement_pct=c["agree"], ARI=c["ARI"], NMI=c["NMI"],
                                uncertain_n=mv["uncertain_n"], uncertain_pct=round(mv["uncertain_pct"], 1))
# 2. O + ICU-exit truncation, r1depth chains
mt = json.load(open(W + "run_metrics_O_trunc_r1depth.json"))
runs = UO + "cluster/runs/"
ch = {k: lab(runs + f"eicu__r1_original_uo_na_icutrunc__K3__c{k}__r1depth__O01/assignments.csv") for k in range(1, 9)}
pair = {k: compare(ch[k], ch[1]) for k in range(1, 9)}
out["2_mode_membership_vs_chain1"] = {k: dict(agree=pair[k]["agree"], ARI=pair[k]["ARI"], same_mode=bool(pair[k]["agree"] >= 95 and pair[k]["ARI"] >= 0.90)) for k in range(1, 9)}
rows = {}
for k in range(1, 9):
    cp = compare(ch[k], prim); cr = compare(ch[k], r1e)
    sizes = [int(np.sum(cp["x"] == g)) for g in (2, 1, 3)]
    m = mt[f"eicu__r1_original_uo_na_icutrunc__K3__c{k}__r1depth__O01"]
    rows[k] = dict(sizes_RR_DR_PW=sizes, agree_O=cp["agree"], ARI_O=cp["ARI"], NMI_O=cp["NMI"], agree_R1=cr["agree"], ARI_R1=cr["ARI"],
                   uncertain_pct=round(m["uncertain_pct"], 1), high_lag1_pct=m["high_lag1_pct"], ess_min=m["ess_min"], ess_median=m["ess_median"])
out["2_trunc_chains"] = rows
main = [k for k in (1, 2, 3, 4, 7, 8) if out["2_mode_membership_vs_chain1"][k]["same_mode"]]
rng = lambda key: [min(rows[k][key] for k in main), max(rows[k][key] for k in main)]
out["2_trunc_main_mode_chains"] = main
out["2_trunc_ranges"] = {key: rng(key) for key in ["agree_O", "ARI_O", "NMI_O", "agree_R1", "ARI_R1", "uncertain_pct", "high_lag1_pct", "ess_min", "ess_median"]}
out["2_trunc_ranges"]["sizes_RR"] = [min(rows[k]["sizes_RR_DR_PW"][0] for k in main), max(rows[k]["sizes_RR_DR_PW"][0] for k in main)]
out["2_trunc_ranges"]["sizes_DR"] = [min(rows[k]["sizes_RR_DR_PW"][1] for k in main), max(rows[k]["sizes_RR_DR_PW"][1] for k in main)]
out["2_trunc_ranges"]["sizes_PW"] = [min(rows[k]["sizes_RR_DR_PW"][2] for k in main), max(rows[k]["sizes_RR_DR_PW"][2] for k in main)]
# 3. MIMIC death truncation
mm = json.load(open(W + "run_metrics_mimic_deathtrunc.json"))
cruns = C3 + "cluster/runs/"
mrows = {}
for k in (1, 2, 3, 7, 8):
    a = lab(cruns + f"mimic__r1_original_deathtrunc__K3__c{k}__r1depth__C301/assignments.csv")
    cr = compare(a, r1m)
    m = mm[f"mimic__r1_original_deathtrunc__K3__c{k}__r1depth__C301"]
    n = len(a); cnt = np.bincount(list(a.values()))[1:]
    mrows[k] = dict(agree_R1=cr["agree"], ARI_R1=cr["ARI"], NMI_R1=cr["NMI"], uncertain_pct=round(m["uncertain_pct"], 1),
                    min_group_pct=round(100 * cnt.min() / n, 1), high_lag1_pct=m["high_lag1_pct"], ess_min=m["ess_min"], ess_median=m["ess_median"])
out["3_mimic_deathtrunc_chains"] = mrows
out["3_n"] = "4,713 minus <10"
out["3_ranges"] = {key: [min(v[key] for v in mrows.values()), max(v[key] for v in mrows.values())] for key in next(iter(mrows.values()))}
for r in [out["2_trunc_chains"], out["3_mimic_deathtrunc_chains"]]:
    for v in r.values():
        v.pop("x", None)
json.dump(out, open(W + "extra_S8_S9B_aggregates.json", "w"), indent=1, default=str)
print(json.dumps(out, default=str))
