"""(a) Early-event restriction: exclude death <=48 h after onset, ICU discharge alive <=24 h after onset, documented RRT.
Writes private restricted stay-id files; prints aggregates only."""
import json, os, hashlib
os.umask(0o077)
import sys; sys.path.insert(0, os.path.dirname(__file__))
from c3_common import *
out = {}
for co in ["mimic", "aumc", "eicu"]:
    M = events(co)
    d48 = M.death_h.notna() & (M.death_h <= 48)
    x24 = (M.icu_death == 0) & M.icu_out_h.notna() & (M.icu_out_h <= 24)
    rrt = M.is_rrt == 1
    excl = d48 | x24 | rrt
    K = M.loc[~excl, ["stay_id", "group"]]
    p = W + f"private/early_event_restricted_ids_{co}.csv"
    K.to_csv(p, index=False)
    by = lambda m: {NAME[g]: int(m[M.group == g].sum()) for g in (1, 2, 3)}
    out[co] = dict(n=len(M), excluded=int(excl.sum()), retained=len(K),
                   retained_by_group={NAME[g]: int((K.group == g).sum()) for g in (1, 2, 3)},
                   excl_death48_by_group=by(d48), excl_icuexit24_alive_by_group=by(x24), excl_rrt_by_group=by(rrt),
                   missing_icu_out=int(M.icu_out_h.isna().sum()),
                   file=p, sha256=hashlib.sha256(open(p, "rb").read()).hexdigest())
json.dump(out, open(W + "private/early_event_restricted_receipt.json", "w"), indent=1)
for co, r in out.items():
    print(co, {k: v for k, v in r.items() if k not in ("file", "sha256")})
