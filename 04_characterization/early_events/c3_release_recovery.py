"""Release table for recovery: percentages by cohort x group x category for all / excl ICU exit alive <=24 h / <=48 h.
Primary suppression: cells with 1-9 admissions -> '<10'; secondary suppression within each group x measure x scenario so
suppressed cells cannot be derived from the denominator; group-level exclusion counts <10 shown as '<10'.
Denominators are not released for post-exclusion scenarios."""
import os, sys, json
os.umask(0o077)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c3_common import *
X = pd.read_csv(W + "private/recovery_all_cells.csv")
meta = json.load(open(W + "private/recovery_meta.json"))["meta"]
X = X[X.scenario != "all_R1labels"]
cats = {"extent": ["Full renal recovery", "Partial renal recovery", "Worsening renal function"],
        "timing": ["Transient AKI", "Persistent AKI"]}
out = []
for (co, sc, me, g), d in X.groupby(["cohort", "scenario", "measure", "group"]):
    cells = {c: (int(d[d.category == c].n.sum()), float(d[d.category == c].pct.sum())) for c in cats[me]}
    small = [c for c, (n, _) in cells.items() if 0 < n < 10]
    sup_set = set(small)
    if small:
        rest = sorted([c for c in cells if c not in sup_set], key=lambda c: cells[c][0])
        if rest:
            sup_set.add(rest[0])
    for c, (n, p) in cells.items():
        out.append(dict(cohort=co, scenario=sc, measure=me, group=g, category=c,
                        pct=("<10 adm" if c in small else ("suppressed" if c in sup_set else f"{p:.1f}"))))
T = pd.DataFrame(out)
W2 = T.pivot_table(index=["cohort", "measure", "category", "group"], columns="scenario", values="pct", aggfunc="first").reset_index()
W2 = W2[["cohort", "measure", "category", "group", "all", "excl_icu_exit_alive_24h", "excl_icu_exit_alive_48h"]]
order = {"DR": 0, "RR": 1, "PW": 2}
W2 = W2.sort_values(["cohort", "measure", "category", "group"], key=lambda s: s.map(order) if s.name == "group" else s)
W2.to_csv(W + "release/recovery_excl_early_icu_exit.csv", index=False)
exc = {}
for co, m in meta.items():
    exc[co] = dict(n=m["n"])
    for tag in ["excl_icu_exit_alive_24h", "excl_icu_exit_alive_48h"]:
        exc[co][tag] = dict(total=m[f"excluded_{tag}"], by_group={g: sup(v) if v else "0" for g, v in m[f"excluded_by_group_{tag}"].items()})
json.dump(exc, open(W + "release/recovery_exclusion_counts.json", "w"), indent=1)
print(W2.to_string(index=False))
print(json.dumps(exc))
