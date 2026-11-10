"""(c) Agreement of MIMIC death-truncated refits (r1depth, 8 chains) with R1 labels: overall %, ARI, and changes among the
53 admissions with post-death windows vs the remaining admissions. Aggregates only; counts 1-9 shown as '<10'."""
import csv, itertools, json, os, sys
import numpy as np
os.umask(0o077)
CL = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/"
W = os.environ["SAKI_EARLY_EVENTS_DIR"].rstrip("/") + "/"

def lab(p, g="group"):
    with open(p) as f:
        return {int(float(r["stay_id"])): int(float(r[g])) for r in csv.DictReader(f)}

def best_map(a, b, ids):
    best = None
    for p in itertools.permutations([1, 2, 3]):
        m = {k + 1: p[k] for k in range(3)}
        sc = sum(m[a[i]] == b[i] for i in ids)
        if best is None or sc > best[0]:
            best = (sc, m)
    return best

def ari(x, y):
    ux, uy = np.unique(x), np.unique(y)
    tab = np.array([[np.sum((x == i) & (y == j)) for j in uy] for i in ux])
    c2 = lambda n: n * (n - 1) / 2
    s = sum(c2(v) for v in tab.ravel()); sa = sum(c2(v) for v in tab.sum(1)); sb = sum(c2(v) for v in tab.sum(0))
    e = sa * sb / c2(len(x)); return (s - e) / (0.5 * (sa + sb) - e)

sup = lambda n: "<10" if 0 < n < 10 else int(n)
r1 = lab(CL + "r1_reference_01/mimic_labels.csv")
aff = {int(float(r["stay_id"])) for r in csv.DictReader(open(W + "private/deathtrunc_affected_ids_mimic.csv"))}
rows = []
for c in range(1, 9):
    d = f"{W}cluster/runs/mimic__r1_original_deathtrunc__K3__c{c}__r1depth__C301/"
    st = json.load(open(d + "status.json")) if os.path.exists(d + "status.json") else {"status": "NOT_STARTED"}
    if st["status"] != "COMPLETED_SAMPLING_NOT_CONVERGENCE_VERDICT":
        rows.append(dict(chain=c, status=st["status"])); continue
    a = lab(d + "assignments.csv")
    ids = sorted(set(a) & set(r1))
    sc, m = best_map(a, r1, ids)
    x = np.array([m[a[i]] for i in ids]); y = np.array([r1[i] for i in ids])
    ch_aff = sum(1 for i in ids if i in aff and m[a[i]] != r1[i])
    ch_rest = sum(1 for i in ids if i not in aff and m[a[i]] != r1[i])
    n_aff = sum(1 for i in ids if i in aff)
    n = len(a); frac = sorted(round(100 * v / n, 1) for v in np.bincount(list(a.values()))[1:])
    rows.append(dict(chain=c, status="OK", mean_deviance=round(st.get("mean_deviance", float("nan")), 1), class_pct=frac,
                     n_compared=len(ids), agree_pct=round(100 * sc / len(ids), 2), ARI=round(ari(x, y), 3),
                     affected_present=n_aff, affected_changed=sup(ch_aff),
                     rest_changed_pct=round(100 * ch_rest / (len(ids) - n_aff), 2)))
json.dump(dict(chains=rows, affected_total=len(aff), affected_removed_entirely="<10"),
          open(W + "release/c_deathtrunc_agreement.json", "w"), indent=1)
for r in rows:
    print(r)
