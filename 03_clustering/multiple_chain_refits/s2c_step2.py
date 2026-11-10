"""S2C step 2: per-mode summary of the eICU O chains from the summarize_cluster_batch.R output (same locked rule), plus agreement of
each chain (assignments.csv = argmax posterior mean) with the canonical O primary labels and with R1. Aggregates only."""
import csv, itertools, json, os, sys
import numpy as np
os.umask(0o077)
CL = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/"
W = os.environ["SAKI_S2C_DIR"].rstrip("/") + "/"
batch, scen, label = sys.argv[1], sys.argv[2], sys.argv[3]
S = json.load(open(W + f"cluster_root/analysis/{batch}/summary.json"))
case = f"eicu__{scen}__3"; v = S[case]; n = v["admissions"]

def lab(p):
    with open(p) as f:
        return {int(float(r["stay_id"])): int(float(r["group"])) for r in csv.DictReader(f)}

def cmp(a, b):
    ids = sorted(set(a) & set(b)); best = None
    for p in itertools.permutations([1, 2, 3]):
        m = {k + 1: p[k] for k in range(3)}; sc = sum(m[a[i]] == b[i] for i in ids)
        if best is None or sc > best[0]: best = (sc, m)
    x = np.array([best[1][a[i]] for i in ids]); y = np.array([b[i] for i in ids])
    ux, uy = np.unique(x), np.unique(y)
    tab = np.array([[np.sum((x == i) & (y == j)) for j in uy] for i in ux]); c2 = lambda q: q * (q - 1) / 2
    s = sum(c2(t) for t in tab.ravel()); sa = sum(c2(t) for t in tab.sum(1)); sb = sum(c2(t) for t in tab.sum(0))
    e = sa * sb / c2(len(ids))
    return 100 * best[0] / len(ids), (s - e) / (0.5 * (sa + sb) - e), len(ids)

prim = lab(os.environ["SAKI_EICU_UO_DIR"].rstrip("/") + "/primary/eicu_O_primary_labels.csv")
r1 = lab(CL + "r1_reference_01/eicu_labels.csv")
runs = W + "cluster_root/runs/"
modes = {k: m for k, m in v["diagnostics"].items() if k != "all_chains"}
dmin = min(m["mean_deviance"] for m in modes.values())
sizes = {c["chain"]: c["sizes"] for c in v["class_sizes"].values()}
num = lambda x: x if isinstance(x, (int, float)) else None
rows = []
for name, m in sorted(modes.items(), key=lambda x: x[1]["mean_deviance"]):
    ch = m["chains"] if isinstance(m["chains"], list) else [m["chains"]]
    rhat, bulk, tail = num(m["maximum_rhat"]), num(m["minimum_bulk_ESS"]), num(m["minimum_tail_ESS"])
    mari, magr = num(m["minimum_pairwise_ARI"]), num(m["minimum_matched_agreement"])
    qual = bool(m["enough_chains"] and m["global_parameter_diagnostics_pass"] and mari is not None and mari >= .90 and magr is not None and magr >= .95)
    ap = [cmp(lab(runs + f"eicu__{scen}__K3__c{c}__{v['profile']}__O01/assignments.csv"), prim) for c in ch]
    ar = [cmp(lab(runs + f"eicu__{scen}__K3__c{c}__{v['profile']}__O01/assignments.csv"), r1) for c in ch]
    sm = min(min(sizes[c]) for c in ch)
    rows.append({"Scenario": label, "Mode (by mean deviance)": len(rows) + 1, "Chains": f"{len(ch)} ({' '.join(map(str, sorted(ch)))})",
                 "Δ mean deviance": f"{m['mean_deviance'] - dmin:,.1f}",
                 "Max R-hat": f"{rhat:.4f}" if rhat else "n/a (<4 chains)",
                 "Min bulk / tail ESS": f"{int(bulk):,} / {int(tail):,}" if bulk else "n/a (<4 chains)",
                 "Min between-chain ARI / agreement (%)": f"{mari:.3f} / {100*magr:.1f}" if len(ch) > 1 else "single chain",
                 "Meets locked rule": "Yes" if qual else "No",
                 "Smallest class (%)": "<1 (<10 admissions)" if 0 < sm < 10 else f"{100*sm/n:.1f}",
                 "Agreement with O primary, % (min ARI)": f"{min(x[0] for x in ap):.1f}–{max(x[0] for x in ap):.1f} ({min(x[1] for x in ap):.3f})",
                 "Agreement with R1, % (min ARI)": f"{min(x[0] for x in ar):.1f}–{max(x[0] for x in ar):.1f} ({min(x[1] for x in ar):.3f})",
                 "n_compared": ap[0][2]})
q = [r for r in rows if r["Meets locked rule"] == "Yes"]
for r in rows:
    r["Selected"] = "Yes" if q and r is min(q, key=lambda z: float(z["Δ mean deviance"].replace(",", ""))) else ""
out = W + f"release/S2C_{batch}.csv"
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    print(" | ".join(str(x) for x in r.values()))
