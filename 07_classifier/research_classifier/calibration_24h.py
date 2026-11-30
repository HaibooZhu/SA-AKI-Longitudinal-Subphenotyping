"""Read saved terminal model predictions on the data host. Emit aggregates only."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.optimize import root
from scipy.special import expit

CLASSES = (("DR", 1), ("RR", 2), ("PW", 3))
SIZES = {"internal": 1227, "external": 2183}


def calibration(y, raw_prob, dtype=None):
    prob = np.clip(np.asarray(raw_prob, dtype=dtype), 1e-6, 1 - 1e-6)
    logit = np.log(prob / (1 - prob))
    x = np.column_stack([np.ones_like(prob), logit])
    beta = np.zeros(2)
    for _ in range(100):
        mean = expit(x @ beta)
        weights = mean * (1 - mean)
        change = np.linalg.solve(x.T @ (x * weights[:, None]), x.T @ (y - mean))
        beta += change
        if max(abs(change)) < 1e-12:
            break
    return beta, x


def wilson(k, n):
    z = 1.959963984540054
    q = k / n
    mid = (q + z*z / (2*n)) / (1 + z*z/n)
    radius = z * np.sqrt(q*(1-q)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return max(0, mid-radius), min(1, mid+radius)


def split_bins(y, probabilities):
    index = pd.qcut(probabilities, q=10, labels=False, duplicates="drop")
    groups = [np.flatnonzero(index == i) for i in sorted(set(index))]
    initial = len(groups)

    def valid(indices):
        n = len(indices)
        k = int(y[indices].sum())
        return n >= 10 and (k == 0 or k >= 10) and (n-k == 0 or n-k >= 10)

    while not all(valid(group) for group in groups):
        i = next(i for i, group in enumerate(groups) if not valid(group))
        if len(groups) <= 1:
            raise ValueError("Insufficient privacy-safe bins")
        center = probabilities[groups[i]].mean()
        neighbor = min(
            (j for j in (i-1, i+1) if 0 <= j < len(groups)),
            key=lambda j: (abs(probabilities[groups[j]].mean() - center), j),
        )
        lo, hi = sorted((i, neighbor))
        groups[lo:hi+1] = [np.concatenate(groups[lo:hi+1])]
    assert sum(map(len, groups)) == len(y)
    assert len(np.unique(np.concatenate(groups))) == len(y)

    rows = []
    for i, ix in enumerate(groups, start=1):
        n = len(ix)
        k = int(y[ix].sum())
        low, high = wilson(k, n)
        rows.append(dict(bin=i, n=n, mean_predicted=float(probabilities[ix].mean()),
                         observed_fraction=k/n, lower95=low, upper95=high))
    return rows, initial


def run(args):
    expected = json.loads(args.table_s7)
    checked, predictions, manifest = [], {}, {}
    for split, n in SIZES.items():
        path = args.predictions / f"private_predictions_{split}.pkl"
        with path.open("rb") as handle:
            manifest[split] = file_digest(handle, "sha256").hexdigest()
        frame = pd.read_pickle(path)
        assert len(frame) == n and frame.stay_id.is_unique
        assert frame.groupHPD.isin((1, 2, 3)).all()
        p = frame[[f"p_{label}" for label, _ in CLASSES]].to_numpy()
        assert np.isfinite(p).all() and (p >= 0).all() and (p <= 1).all()
        assert np.max(np.abs(p.sum(axis=1)-1)) < 1e-6
        predictions[split] = frame
        for label, value in CLASSES:
            y = frame.groupHPD.eq(value).to_numpy(dtype=float)
            assert int(y.sum()) == expected[split][label]["n"]
            beta, design = calibration(y, frame[f"p_{label}"].to_numpy())
            x = design.astype(float)
            other = root(lambda b: x.T @ (y - expit(x @ b)), [0.0, 1.0])
            residual = float(np.max(np.abs(x.T @ (y - expit(x @ other.x)))))
            passed = all(round(float(value), 3) == target
                         for value, target in zip(beta, expected[split][label]["beta"]))
            checked.append(dict(
                split=split, category=label, intercept=float(beta[0]), slope=float(beta[1]),
                independent_score_solution_max_abs_delta=float(np.max(np.abs(other.x-beta))),
                independent_pass=bool(residual < 1e-7 and np.max(np.abs(other.x-beta)) < 1e-8),
                matches_submitted_rounding=passed,
            ))
    ok = all(row["matches_submitted_rounding"] and row["independent_pass"] for row in checked)
    out = dict(calibration_gate_pass=ok, comparisons=len(checked)*2,
               source_sha256=manifest, numpy=np.__version__, pandas=pd.__version__,
               scipy=scipy.__version__, recalibration=checked, patient_rows_exported=False)
    if ok and args.bins:
        out["bins"] = []
        out["panel_checks"] = []
        for split, frame in predictions.items():
            for label, value in CLASSES:
                y = frame.groupHPD.eq(value).to_numpy(dtype=int)
                p = frame[f"p_{label}"].to_numpy(dtype=float)
                items, initial = split_bins(y, p)
                assert round(sum(row["n"]*row["observed_fraction"] for row in items)) == y.sum()
                assert abs(sum(row["n"]*row["mean_predicted"] for row in items)-p.sum()) < 1e-9
                out["panel_checks"].append(dict(split=split, category=label,
                                               initial_bins=initial, released_bins=len(items),
                                               n=sum(row["n"] for row in items),
                                               all_bins_disclosure_checked=True))
                out["bins"].extend(dict(split=split, category=label, **row) for row in items)
    print(json.dumps(out, indent=2, allow_nan=False))
    return 0 if ok else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--table-s7", required=True, help="JSON aggregate reference read from the submitted table")
    parser.add_argument("--bins", action="store_true", help="After the reference check, emit protected decile summaries")
    raise SystemExit(run(parser.parse_args()))
