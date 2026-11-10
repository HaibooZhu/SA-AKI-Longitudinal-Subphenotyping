"""S2C step 1: per cohort x K x mode summary of the original-input multi-chain refits from the summarize_cluster_batch.R outputs (read-only).
Locked rule: >=4 chains; all population parameters (incl. covariance) R-hat <=1.01; bulk & tail ESS >=400;
min between-chain ARI >=0.90 and matched agreement >=0.95; selection = lowest-deviance qualified mode. Aggregates only."""
import csv, json, os
from collections import defaultdict
os.umask(0o077)
A = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/analysis/"
OUT = os.environ["SAKI_S2C_DIR"].rstrip("/") + "/"
# Three-cluster model only (Table S2C).
SRC = {("mimic", 3): "quick01_mimic_r1_original_K3",
       **{(co, 3): f"interim_{co}_r1_original01_relabel" for co in ("eicu", "aumc")}}

def as_list(g):
    return g if isinstance(g, list) else [g]

def r1_agreement(src, co, K):
    p = A + src + "_comparisons/r1_reference_agreement_all.csv"
    out = defaultdict(list)
    if not os.path.exists(p):
        return out
    for r in csv.DictReader(open(p)):
        if r["cohort"] == co and int(r["K"]) == K and r["ARI"] not in ("", "NA"):
            out[r["mode"]].append((int(r["chain"]), r["assignment_rule"], float(r["matched_agreement"]), float(r["ARI"])))
    return out

def popdiag_sets(src, case):
    p = A + src + "/population_diagnostics.csv"
    s = defaultdict(lambda: dict(n=0, rhat=0.0, bulk=1e18, tail=1e18))
    for r in csv.DictReader(open(p)):
        if r["case"] != case:
            continue
        d = s[r["set"]]; d["n"] += 1
        if r["exact_constant"] == "TRUE":
            continue
        d["rhat"] = max(d["rhat"], float(r["rhat"])); d["bulk"] = min(d["bulk"], float(r["bulk_ESS"])); d["tail"] = min(d["tail"], float(r["tail_ESS"]))
    return s

rows = []
for (co, K), src in SRC.items():
    S = json.load(open(A + src + "/summary.json"))
    case = f"{co}__r1_original__{K}"
    v = S[case]; n = v["admissions"]
    modes = {k: m for k, m in v["diagnostics"].items() if k != "all_chains"}
    pdsets = popdiag_sets(src, case)
    agr = r1_agreement(src, co, K) if K == 3 else {}
    sizes = {c["chain"]: c["sizes"] for c in v["class_sizes"].values()}
    devs = {name: m["mean_deviance"] for name, m in modes.items()}
    dmin = min(devs.values())
    for name, m in sorted(modes.items(), key=lambda x: x[1]["mean_deviance"]):
        ch = as_list(m["chains"])
        num = lambda x: x if isinstance(x, (int, float)) else None
        rhat, bulk, tail = num(m["maximum_rhat"]), num(m["minimum_bulk_ESS"]), num(m["minimum_tail_ESS"])
        mari, magr = num(m["minimum_pairwise_ARI"]), num(m["minimum_matched_agreement"])
        qual = bool(m["enough_chains"] and m["global_parameter_diagnostics_pass"] and mari is not None and mari >= 0.90 and magr is not None and magr >= 0.95)
        smallest = min(min(sizes[c]) for c in ch)
        a = agr.get(name, [])
        rows.append(dict(cohort=co, K=K, mode=name, n_chains=len(ch), chains=" ".join(map(str, sorted(ch))),
                         delta_mean_deviance=round(m["mean_deviance"] - dmin, 1), enough_chains=m["enough_chains"],
                         population_diagnostics_pass=m["global_parameter_diagnostics_pass"],
                         max_rhat=None if rhat is None else round(rhat, 4), min_bulk_ESS=None if bulk is None else round(bulk),
                         min_tail_ESS=None if tail is None else round(tail),
                         min_between_chain_ARI=None if mari is None else round(mari, 3), min_between_chain_agreement_pct=None if magr is None else round(100 * magr, 1),
                         meets_locked_rule=qual, smallest_class_pct=round(100 * smallest / n, 2), smallest_class_lt10=(0 < smallest < 10),
                         geweke_flag_frac_range=f"{min(m['single_chain_Geweke_flag_fractions'] if isinstance(m['single_chain_Geweke_flag_fractions'], list) else [m['single_chain_Geweke_flag_fractions']]):.3f}-{max(m['single_chain_Geweke_flag_fractions'] if isinstance(m['single_chain_Geweke_flag_fractions'], list) else [m['single_chain_Geweke_flag_fractions']]):.3f}",
                         r1_agree_pct_range=(f"{100*min(x[2] for x in a):.1f}-{100*max(x[2] for x in a):.1f}" if a else ""),
                         r1_ARI_min=(round(min(x[3] for x in a), 3) if a else ""),
                         r1_agree_postmean_range=(f"{100*min(x[2] for x in a if x[1]=='posterior_mean'):.1f}-{100*max(x[2] for x in a if x[1]=='posterior_mean'):.1f}" if any(x[1] == 'posterior_mean' for x in a) else ""),
                         popdiag_sets_available=";".join(sorted(pdsets))))
    # selection
    q = [r for r in rows if r["cohort"] == co and r["K"] == K and r["meets_locked_rule"]]
    sel = min(q, key=lambda r: r["delta_mean_deviance"])["mode"] if q else "none"
    for r in rows:
        if r["cohort"] == co and r["K"] == K:
            r["selected_by_locked_rule"] = (r["mode"] == sel)
keys = list(rows[0].keys())
with open(OUT + "private/s2c_step1_full.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
for r in rows:
    print({k: r[k] for k in ["cohort", "K", "mode", "n_chains", "chains", "delta_mean_deviance", "max_rhat", "min_bulk_ESS", "min_tail_ESS",
                             "min_between_chain_ARI", "min_between_chain_agreement_pct", "meets_locked_rule", "selected_by_locked_rule",
                             "smallest_class_pct", "smallest_class_lt10", "geweke_flag_frac_range", "r1_agree_pct_range", "r1_ARI_min", "r1_agree_postmean_range", "popdiag_sets_available"]})
