"""C4 (R1 route): ICU death as the common mortality endpoint.
Labels: R1 for MIMIC-IV/AUMC; eICU canonical O primary labels (zero-filled UO set to missing).
Adjusted ORs: R1 Table S10 code (adjusted_outcomes.py: same covariates, binomial GLM, HC3) with outcome = ICU death.
KM: ICU death within 30 days of SA-AKI onset; patients discharged alive contribute no death events (time 30).
Figure 4: R1 matched sets, same KM definition. Aggregates only; no IDs or rows leave the server."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ME = Path(os.environ["SAKI_OUTCOMES_DIR"])
PRIV, OUT = ME / "private", ME / "aggregate"
SRV = Path(os.environ["SAKI_SOURCE_ROOT"])
sys.path.insert(0, str(HERE))
import adjusted_outcomes as L  # noqa: E402

OLAB = Path(os.environ["SAKI_EICU_UO_DIR"]) / "primary/eicu_O_primary_labels.csv"
R1LAB = Path(os.environ["SAKI_CLUSTER_ROOT"]) / "r1_reference_01"
RSCRIPT = Path(os.environ.get("SAKI_SURVIVAL_RSCRIPT", "Rscript"))
RCODE = HERE / "c4_survfit.R"
NAMES = {1: "DR", 2: "RR", 3: "PW"}
BASIC = {"mimic": "00.data_mimic/feature_data/df_mimic_basicinfo.csv",
         "eicu": "00.data_eicu/feature_data/df_eicu_basicinfo.csv",
         "aumc": "00.data_aumc/feature_data/df_aumc_basicinfo.csv"}
EVENT = {"mimic": "00.data_mimic/disease_definition/AKI/sk_event_time.csv",
         "eicu": "00.data_eicu/disease_definition/AKI/eicu_saki_event_time.csv",
         "aumc": "00.data_aumc/disease_definition/AKI/aumcdb_sk_event_time.csv"}
MATCH = {"mimic": "06.fluid_resuscitation/01.mimic/df_diuretic_responsitive_match.csv",
         "aumc": "06.fluid_resuscitation/02.aumc/df_diuretic_responsitive_match.csv"}
DIU_ALL = {"mimic": "06.fluid_resuscitation/01.mimic/mimic_diuretic_survival.csv",
           "aumc": "06.fluid_resuscitation/02.aumc/aumcdb_diuretic_survival.csv"}
GRID = np.round(np.arange(0, 30.0001, 0.25), 2)
CAP = 30.0


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def ids_int(s):
    return pd.to_numeric(s, errors="coerce").round().astype("Int64")


def labels(path):
    d = pd.read_csv(path)
    return pd.Series(d.group.values, index=ids_int(d.stay_id)).astype(int)


def icu_outcome(co, ids):
    """ICU death flag (Table 1 source) and time from SA-AKI onset to ICU death or ICU discharge (days)."""
    b = pd.read_csv(SRV / BASIC[co], low_memory=False)
    b = b[b.stay_id.notna()].copy()
    b["stay_id"] = ids_int(b.stay_id)
    b = b[b.stay_id.isin(ids)]
    keep = ["stay_id", "icu_expire_flag"] + [c for c in ("deathtime", "subject_id") if c in b.columns]
    b = b[keep].drop_duplicates()
    assert not b.stay_id.duplicated().any(), f"{co}: duplicated basicinfo rows"
    e = pd.read_csv(SRV / EVENT[co], low_memory=False)
    e["stay_id"] = ids_int(e.stay_id)
    e = e[e.stay_id.isin(ids)]
    assert not e.stay_id.duplicated().any()
    d = pd.DataFrame({"stay_id": ids}).merge(b, on="stay_id", how="left").merge(e, on="stay_id", how="left")
    if co == "mimic":
        onset, out = pd.to_datetime(d.saki_onset), pd.to_datetime(d.outtime)
        death = pd.to_datetime(d.deathtime, errors="coerce")
        t_out = (out - onset).dt.total_seconds() / 86400
        t_death = (death - onset).dt.total_seconds() / 86400
    else:
        t_out = (d.outtime - d.saki_onset) / 24
        dcol = "dateofdeath" if co == "aumc" else None
        t_death = (d[dcol] - d.saki_onset) / 24 if dcol else pd.Series(np.nan, index=d.index)
    d["icu_death"] = pd.to_numeric(d.icu_expire_flag, errors="coerce")
    t_end = np.where(d.icu_death.eq(1) & t_death.notna(), np.minimum(t_death, t_out), t_out)
    d["t_end_day"] = t_end
    d["km_event"] = (d.icu_death.eq(1) & (d.t_end_day <= CAP)).astype(int)
    d["km_time"] = np.where(d.km_event.eq(1), np.clip(d.t_end_day, 0.01, CAP), CAP)
    d["patient_id"] = d.subject_id.astype(str) if "subject_id" in d.columns else d.stay_id.astype(str)
    qc = dict(n=len(d), icu_death_na=int(d.icu_death.isna().sum()), t_end_na=int(pd.isna(d.t_end_day).sum()),
              t_end_nonpositive=int((d.t_end_day <= 0).sum()),
              deaths=int(d.icu_death.sum()), deaths_within_30d=int(d.km_event.sum()))
    return d[["stay_id", "patient_id", "icu_death", "t_end_day", "km_time", "km_event"]], qc


def effects(co, frame, outcome, population, tag):
    rows = []
    for variant in ("primary_onset_nonrenal_sofa", "minimal_baseline"):
        sel, comp, fit = L.fit_model(frame, outcome, variant, population)
        eff = L.extract_group_effects(co, outcome, variant, population, sel, comp, fit)
        eff["analysis"] = tag
        rows.append(eff)
    return pd.concat(rows, ignore_index=True)


def main():
    PRIV.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    olab = labels(OLAB)
    eff_rows, rate_rows, qc_all, km_rows, f4_rows, s6_rows = [], [], {}, [], [], []
    for co in ("mimic", "aumc", "eicu"):
        frame, lineage, _ = L.load_cohort(SRV, co)
        frame["stay_id"] = ids_int(frame.stay_id)
        r1 = labels(R1LAB / f"{co}_labels.csv")
        r1_match = float((frame.groupHPD.astype(int).values == r1.reindex(frame.stay_id).values).mean())
        frame["groupHPD_R1"] = frame.groupHPD.astype(int)
        if co == "eicu":
            frame["groupHPD"] = olab.reindex(frame.stay_id).values
            assert frame.groupHPD.notna().all()
        frame["groupHPD"] = frame.groupHPD.astype(int)
        icu, qc = icu_outcome(co, frame.stay_id)
        frame = frame.merge(icu, on="stay_id", how="left", validate="one_to_one")
        qc.update(r1_labels_match_sk_survival=round(r1_match, 4), lineage=lineage)
        qc_all[co] = qc
        # ICU mortality by group (R1 labels for verification of Table 1; current labels)
        for lab_col, lab_name in (("groupHPD_R1", "R1"), ("groupHPD", "current")):
            for g, part in frame.groupby(lab_col):
                rate_rows.append(dict(cohort=co, labels=lab_name, group=NAMES[g], n=len(part),
                                      icu_deaths=int(part.icu_death.sum()),
                                      icu_mortality_pct=round(100 * part.icu_death.mean(), 1)))
            rate_rows.append(dict(cohort=co, labels=lab_name, group="overall", n=len(frame),
                                  icu_deaths=int(frame.icu_death.sum()),
                                  icu_mortality_pct=round(100 * frame.icu_death.mean(), 1)))
        # adjusted ORs: ICU death, overall and day-7 survivors (R1 landmark definition)
        eff_rows.append(effects(co, frame, "icu_death", "overall", "icu_death_overall"))
        eff_rows.append(effects(co, frame, "icu_death", "day7_all_survivors", "icu_death_day7_survivors"))
        # fidelity: R1 28-day OR replay with R1 labels (MIMIC/AUMC unchanged; eICU R1 labels)
        f_r1 = frame.copy()
        f_r1["groupHPD"] = f_r1.groupHPD_R1
        eff_rows.append(effects(co, f_r1, "mortality_28d", "overall", "R1_replay_mortality28_R1labels"))
        # early-event restricted population (04_characterization/early_events/c3_a_restricted_ids.py), if available
        rp = Path(os.environ["SAKI_EARLY_EVENTS_DIR"]) / f"private/early_event_restricted_ids_{co}.csv"
        if rp.exists():
            keep = set(ids_int(pd.read_csv(rp).stay_id).dropna())
            eff_rows.append(effects(co, frame[frame.stay_id.isin(keep)].copy(), "icu_death", "overall",
                                    "icu_death_early_events_excluded"))
            qc_all[co]["early_event_restricted_n"] = int(frame.stay_id.isin(keep).sum())
            qc_all[co]["early_event_file_sha256"] = sha(rp)
        frame.assign(cohort=co)[["cohort", "stay_id", "patient_id", "groupHPD", "km_time", "km_event"]] \
            .to_csv(PRIV / f"{co}_icu_km_private.csv", index=False)
        for g, part in frame.groupby("groupHPD"):
            km_rows.append(part.assign(panel=f"fig3C|{co}", arm=NAMES[g])[["panel", "arm", "patient_id", "km_time", "km_event"]])
        # Figure 4 (matched sets) and S6 (unadjusted diuretic use), MIMIC and AUMC only
        if co in MATCH:
            m = pd.read_csv(SRV / MATCH[co], usecols=["stay_id", "label_diu_res", "groupHPD", "mortality_28d", "survival_28day"])
            m["stay_id"] = ids_int(m.stay_id)
            m = m.drop_duplicates("stay_id")
            z = m.merge(frame[["stay_id", "patient_id", "km_time", "km_event", "groupHPD_R1"]], on="stay_id", how="left")
            qc_all[co]["fig4_matched_n"] = len(z)
            qc_all[co]["fig4_missing_outcome"] = int(z.km_time.isna().sum())
            qc_all[co]["fig4_group_matches_R1"] = float((z.groupHPD == z.groupHPD_R1).mean())
            for g, part in z.groupby("groupHPD"):
                for lab, q in part.groupby("label_diu_res"):
                    f4_rows.append(q.assign(panel=f"fig4|{co}|{NAMES[int(g)]}", arm=str(lab))[["panel", "arm", "patient_id", "km_time", "km_event"]])
                    f4_rows.append(q.assign(panel=f"fig4R1check|{co}|{NAMES[int(g)]}", arm=str(lab), km_time=q.survival_28day,
                                            km_event=q.mortality_28d)[["panel", "arm", "patient_id", "km_time", "km_event"]])
            a = pd.read_csv(SRV / DIU_ALL[co], low_memory=False)
            qc_all[co]["s6_columns_has_is_diu_byid"] = "is_diu_byid" in a.columns
            if "is_diu_byid" in a.columns:
                a["stay_id"] = ids_int(a.stay_id)
                a = a.drop_duplicates("stay_id")[["stay_id", "is_diu_byid", "mortality_28d", "survival_28day"]]
                a = a.merge(frame[["stay_id", "patient_id", "km_time", "km_event"]], on="stay_id", how="inner")
                qc_all[co]["s6_n"] = len(a)
                s6_rows.append(a.assign(panel=f"s6|{co}", arm=a.is_diu_byid.astype(str))[["panel", "arm", "patient_id", "km_time", "km_event"]])
                s6_rows.append(a.assign(panel=f"s6R1check|{co}", arm=a.is_diu_byid.astype(str), km_time=a.survival_28day,
                                        km_event=a.mortality_28d)[["panel", "arm", "patient_id", "km_time", "km_event"]])
    allkm = pd.concat(km_rows + f4_rows + s6_rows, ignore_index=True)
    allkm.to_csv(PRIV / "km_input_private.csv", index=False)
    p = subprocess.run([str(RSCRIPT), "--vanilla", str(RCODE), str(PRIV)], capture_output=True, text=True, timeout=900)
    assert "C4_SURVFIT_DONE" in p.stdout, p.stderr[-2000:]
    grid = pd.read_csv(PRIV / "km_grid_private.csv")
    stats = pd.read_csv(PRIV / "km_stats_private.csv")
    # release: curves only where >=10 admissions and >=10 patients remain at risk; risk table '<10'
    ok = []
    for (panel, arm), part in allkm.groupby(["panel", "arm"]):
        t, pid = part.km_time.to_numpy(), part.patient_id.to_numpy()
        for g in GRID:
            sel = t >= g - 1e-9
            ok.append((panel, arm, g, int(sel.sum()) >= 10 and len(set(pid[sel])) >= 10))
    ok = pd.DataFrame(ok, columns=["panel", "arm", "time", "ok"])
    grid["arm"] = grid.arm.astype(str)
    grid = grid.merge(ok, on=["panel", "arm", "time"], how="left", validate="one_to_one")
    for c in ("surv", "lower", "upper"):
        grid.loc[~grid.ok.fillna(False), c] = np.nan
        grid[c] = grid[c].round(4)
    grid[["panel", "arm", "time", "surv", "lower", "upper"]].to_csv(OUT / "C4_km_curves.csv", index=False)
    risk = grid[grid.time.isin([0, 10, 20, 30])][["panel", "arm", "time", "n_risk", "ok"]].copy()
    risk["n_risk"] = [str(int(n)) if (o is True and n >= 10) else "<10" for n, o in zip(risk.n_risk, risk.ok)]
    risk.drop(columns="ok").to_csv(OUT / "C4_km_risk.csv", index=False)
    arm_n = allkm.groupby(["panel", "arm"]).agg(n=("km_event", "size"), events=("km_event", "sum")).reset_index()
    arm_n["n"] = [str(v) if v >= 10 else "<10" for v in arm_n.n]
    arm_n["events"] = [str(int(v)) if v >= 10 else "<10" for v in arm_n.events]
    arm_n.to_csv(OUT / "C4_km_arm_counts.csv", index=False)
    stats.to_csv(OUT / "C4_km_stats.csv", index=False)
    eff = pd.concat(eff_rows, ignore_index=True)
    cols = ["cohort", "analysis", "model_variant", "comparison", "adjusted_or", "ci_low", "ci_high", "p_value",
            "n_population", "n_complete", "events", "events_in_compared_group", "events_in_reference_group",
            "events_per_parameter", "model_auc", "converged", "diagnostic_flag"]
    eff = eff[cols]
    for c in ("events_in_compared_group", "events_in_reference_group"):
        eff[c] = [str(int(v)) if v >= 10 else "<10" for v in eff[c]]
    eff.round(4).to_csv(OUT / "C4_adjusted_or.csv", index=False)
    rates = pd.DataFrame(rate_rows)
    rates["icu_deaths"] = [str(v) if v >= 10 else "<10" for v in rates.icu_deaths]
    rates.to_csv(OUT / "C4_icu_mortality_rates.csv", index=False)
    meta = dict(script=str(Path(__file__)), script_sha256=sha(__file__), r_code_sha256=sha(RCODE),
                o_labels_sha256=sha(OLAB), qc=qc_all, patient_data_exported=False,
                outputs={f.name: sha(f) for f in sorted(OUT.glob("C4_*.csv"))})
    (OUT / "C4_receipt.json").write_text(json.dumps(meta, indent=1, default=str))
    print("C4_DONE")


if __name__ == "__main__":
    main()
