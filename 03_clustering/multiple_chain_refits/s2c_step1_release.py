"""Compact publication layout for S2C step 1 (original inputs, three-cluster model) from private/s2c_step1_full.csv."""
import csv, os
os.umask(0o077)
A = os.environ["SAKI_CLUSTER_ROOT"].rstrip("/") + "/analysis/"
OUT = os.environ["SAKI_S2C_DIR"].rstrip("/") + "/"
rows = list(csv.DictReader(open(OUT + "private/s2c_step1_full.csv")))
# posterior-mean-only R1 agreement ranges (ARI min) per K=3 mode
pm = {}
for co, src in [("mimic", "quick01_mimic_r1_original_K3"), ("eicu", "interim_eicu_r1_original01_relabel"), ("aumc", "interim_aumc_r1_original01_relabel")]:
    for r in csv.DictReader(open(A + src + "_comparisons/r1_reference_agreement_all.csv")):
        if r["cohort"] == co and r["K"] == "3" and r["assignment_rule"] == "posterior_mean" and r["ARI"] not in ("", "NA"):
            pm.setdefault((co, r["mode"]), []).append((float(r["matched_agreement"]), float(r["ARI"])))
name = {"mimic": "MIMIC-IV", "eicu": "eICU (original inputs)", "aumc": "AmsterdamUMCdb"}
out = []
for co in ["mimic", "eicu", "aumc"]:
    for K in ["3"]:
        sub = [r for r in rows if r["cohort"] == co and r["K"] == K]
        sub.sort(key=lambda r: float(r["delta_mean_deviance"]))
        for i, r in enumerate(sub, 1):
            diag_ok = r["max_rhat"] not in ("", "None")
            sc = float(r["smallest_class_pct"])
            a = pm.get((co, r["mode"]), [])
            out.append({"Cohort": name[co], "K": K, "Mode (by mean deviance)": i, "Chains": f"{r['n_chains']} ({r['chains']})",
                        "Δ mean deviance": f"{float(r['delta_mean_deviance']):,.1f}",
                        "Max R-hat": f"{float(r['max_rhat']):.4f}" if diag_ok else "n/a (<4 chains)",
                        "Min bulk / tail ESS": f"{int(float(r['min_bulk_ESS'])):,} / {int(float(r['min_tail_ESS'])):,}" if diag_ok else "n/a (<4 chains)",
                        "Min between-chain ARI / agreement (%)": (f"{float(r['min_between_chain_ARI']):.3f} / {float(r['min_between_chain_agreement_pct']):.1f}" if int(r["n_chains"]) > 1 else "single chain"),
                        "Meets locked rule": "Yes" if r["meets_locked_rule"] == "True" else "No",
                        "Selected": "Yes" if r["selected_by_locked_rule"] == "True" else "",
                        "Smallest class (%)": ("<1 (<10 admissions)" if r["smallest_class_lt10"] == "True" else f"{sc:.1f}"),
                        "Agreement with R1, % (min ARI)": (f"{100*min(x[0] for x in a):.1f}–{100*max(x[0] for x in a):.1f} ({min(x[1] for x in a):.3f})" if a and K == "3" else ("" if K != "3" else "—"))})
with open(OUT + "release/S2C_original_inputs_K3.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
for r in out:
    print(" | ".join(str(v) for v in r.values()))
