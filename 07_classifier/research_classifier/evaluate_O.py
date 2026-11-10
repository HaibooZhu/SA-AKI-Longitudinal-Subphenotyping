"""Evaluate refitted classifiers exactly as R1 did, plus class-level bootstrap CIs.

For each fitted window root (R1 refit layout), external AUMC predictions are recomputed with every
calcium_ feature set to missing (R1 adopted rule, adopt_aumc_calcium_missing.py / audit_aumc_calcium.py).
Internal predictions are the refit's saved predictions. Window AUC CIs use the R1 routine
(analyze_windows.analyze: 1000 class-stratified draws, seed 20260922). The 24 h model additionally gets
class-specific sensitivity, specificity, PPV, NPV, F1, calibration intercept/slope (one-vs-rest logistic
recalibration on logit p, IRLS, as R1) with 95% percentile CIs from 2,000 bootstrap resamples of the test set
within each test set (seed 20261110). Predicted class = argmax of the three probabilities (R1 rule).
Writes patient-level files only inside the private eval root; aggregate CSV/JSON to <eval>/aggregate.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '4')
import argparse, json, sys, time, shutil, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve
from autogluon.tabular import TabularPredictor

LEG = Path(__file__).resolve().parent
sys.path.insert(0, str(LEG))
from train import metrics  # noqa: E402
import analyze_windows as aw  # noqa: E402

CLASSES = [1, 2, 3]; NAME = {1: 'DR', 2: 'RR', 3: 'PW'}
PAIRS = [(1, 2, 'DR vs RR'), (1, 3, 'DR vs PW'), (2, 3, 'RR vs PW')]
GRID = np.linspace(0, 1, 201)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()


def calib(yb, prob, iters=100):
    p = np.clip(prob, 1e-6, 1 - 1e-6)
    X = np.column_stack([np.ones_like(p), np.log(p / (1 - p))])
    beta = np.zeros(2)
    for _ in range(iters):
        mu = 1 / (1 + np.exp(-(X @ beta))); w = mu * (1 - mu)
        step = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (yb - mu))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    return float(beta[0]), float(beta[1])


def point(y, P):
    d = {'macro_ovo_auc': float(roc_auc_score(y, P, multi_class='ovo', average='macro', labels=CLASSES))}
    for a, b, lab in PAIRS:
        m = np.isin(y, [a, b]); pa = P[m, a - 1]; pb = P[m, b - 1]
        d[f'auc {lab}'] = float(roc_auc_score(y[m] == a, pa / np.maximum(pa + pb, 1e-15)))
    pred = np.array(CLASSES)[P.argmax(1)]
    for i, c in enumerate(CLASSES):
        t = y == c; p = pred == c
        tp = np.sum(t & p); fn = np.sum(t & ~p); fp = np.sum(~t & p); tn = np.sum(~t & ~p)
        sens = tp / (tp + fn) if tp + fn else np.nan
        spec = tn / (tn + fp) if tn + fp else np.nan
        ppv = tp / (tp + fp) if tp + fp else np.nan
        npv = tn / (tn + fn) if tn + fn else np.nan
        f1 = 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) else np.nan
        ic, sl = calib(t.astype(float), P[:, i])
        n = NAME[c]
        d.update({f'{n} sensitivity': sens, f'{n} specificity': spec, f'{n} PPV': ppv, f'{n} NPV': npv,
                  f'{n} F1': f1, f'{n} AUC one-vs-rest': float(roc_auc_score(t, P[:, i])),
                  f'{n} calibration intercept': ic, f'{n} calibration slope': sl})
    return d


def calcium_missing_external(win, out):
    df = pd.read_pickle(win / 'data/external.pkl')
    saved = pd.read_pickle(win / 'private_predictions_external.pkl')
    pd.testing.assert_frame_equal(df[['stay_id', 'groupHPD']], saved[['stay_id', 'groupHPD']])
    assert set(df.dataset) == {'aumcdb'}
    X = df.drop(columns=['stay_id', 'dataset', 'groupHPD'])
    ca = [c for c in X if c.startswith('calcium_')]
    pr = TabularPredictor.load(str(win / 'predictor'), verbosity=0)
    model = pr.model_best
    old = pr.predict_proba(X, model=model).loc[:, [1, 2, 3]].to_numpy()
    err = float(np.max(np.abs(old - saved[['p_DR', 'p_RR', 'p_PW']].to_numpy())))
    assert err < 1e-7, err
    Xc = X.copy(); Xc.loc[:, ca] = np.nan
    new = pr.predict_proba(Xc, model=model).loc[:, [1, 2, 3]].to_numpy()
    assert np.isfinite(new).all() and np.allclose(new.sum(1), 1, atol=1e-6)
    priv = saved.copy(); priv[['p_DR', 'p_RR', 'p_PW']] = new
    priv.to_pickle(out / 'private_predictions_external.pkl')
    return {'model': model, 'calcium_features': len(ca), 'saved_external_reproduced_max_abs': err}


def main(a):
    os.umask(0o077)
    ev = a.eval_root; ev.mkdir(parents=True, exist_ok=False)
    agg = ev / 'aggregate'; agg.mkdir()
    rows, info = [], {}
    for h in a.hours:
        win = a.fit_root / f'window_{h:02d}h'
        assert json.loads((win / 'COMPLETE.json').read_text())['saved_predictor_reproduces_probabilities']
        w = ev / f'window_{h:02d}h'; w.mkdir()
        (w / 'data').symlink_to(win / 'data', target_is_directory=True)
        (w / 'private_predictions_internal.pkl').symlink_to(win / 'private_predictions_internal.pkl')
        (w / 'model_locked.json').write_text(json.dumps({'model': json.loads((win / 'fit_verification.json').read_text())['model'],
                                                         'time': (win / 'plan.json').stat().st_mtime}))
        info[f'{h}h'] = calcium_missing_external(win, w)
        info[f'{h}h']['fit_verification'] = json.loads((win / 'fit_verification.json').read_text())
        info[f'{h}h']['input_verification_label_override'] = json.loads((win / 'input_verification.json').read_text()).get('label_override')
        for split in ['internal', 'external']:
            p = pd.read_pickle(w / f'private_predictions_{split}.pkl')
            y = p.groupHPD.to_numpy(dtype=int); P = p[['p_DR', 'p_RR', 'p_PW']].to_numpy()
            rows.append({'split': split, 'n': len(y), **metrics(y, P), 'hours': h, 'model': info[f'{h}h']['model']})
    tab = pd.DataFrame(rows)
    tab.to_csv(ev / 'metrics.csv', index=False)
    shutil.copy2(ev / 'metrics.csv', agg / 'metrics_by_window.csv')
    if sorted(a.hours) == [6, 12, 18, 24, 30, 36]:
        (ev / 'TRAINING_COMPLETE.json').write_text(json.dumps({'time': time.time()}))
        aw.analyze(ev, 1000)
        for f in ['auc_confidence_intervals.csv', 'paired_changes_vs24h.csv', 'evaluation_verification.json']:
            shutil.copy2(ev / f, agg / f)
    # 24 h detail
    res, cls, roc, counts = [], [], [], []
    rng = np.random.default_rng(20261110)
    for split in ['internal', 'external']:
        p = pd.read_pickle(ev / 'window_24h' / f'private_predictions_{split}.pkl')
        y = p.groupHPD.to_numpy(dtype=int); P = p[['p_DR', 'p_RR', 'p_PW']].to_numpy()
        counts.append({'split': split, 'n': len(y), **{NAME[c]: int((y == c).sum()) for c in CLASSES}})
        pt = point(y, P)
        boots = []
        n = len(y)
        for _ in range(a.draws):
            ix = rng.integers(0, n, n)
            boots.append(point(y[ix], P[ix]))
        B = pd.DataFrame(boots)
        for k, v in pt.items():
            lo, hi = np.nanquantile(B[k].to_numpy(dtype=float), [0.025, 0.975])
            res.append({'split': split, 'metric': k, 'estimate': v, 'lower95': lo, 'upper95': hi,
                        'bootstrap_draws': a.draws, 'valid_draws': int(B[k].notna().sum())})
        for a_, b_, lab in PAIRS:
            m = np.isin(y, [a_, b_]); pa = P[m, a_ - 1]; pb = P[m, b_ - 1]
            fpr, tpr, _ = roc_curve(y[m] == a_, pa / np.maximum(pa + pb, 1e-15))
            g = np.array([tpr[fpr <= x].max() for x in GRID])
            for x, t in zip(GRID, g):
                roc.append({'split': split, 'pair': lab, 'n': int(m.sum()), 'fpr': float(x), 'tpr': float(t)})
    pd.DataFrame(res).to_csv(agg / 'metrics_24h_bootstrap2000.csv', index=False)
    pd.DataFrame(roc).to_csv(agg / 'roc_grid_24h.csv', index=False)
    pd.DataFrame(counts).to_csv(agg / 'test_class_counts_24h.csv', index=False)
    (agg / 'eval_info.json').write_text(json.dumps({'fit_root': str(a.fit_root), 'hours': a.hours, 'draws_24h': a.draws,
        'bootstrap_24h': 'patient-level resampling within each test set, seed 20261110, percentile 95% CI',
        'window_cis': 'R1 analyze_windows.analyze (1000 class-stratified draws, seed 20260922)',
        'predicted_class_rule': 'argmax of p_DR, p_RR, p_PW (R1 train.metrics line 41; evaluate_24h.py line 39)',
        'external_rule': 'AUMC calcium_ features set to missing (R1 adopted 2026-09-23)',
        'windows': info, 'script_sha256': sha(Path(__file__))}, indent=1, default=str))
    print(tab[['split', 'hours', 'auc_ovo_macro', 'auc_DR_RR', 'auc_DR_PW', 'auc_RR_PW']].round(4).to_string(index=False), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--fit-root', type=Path, required=True)
    p.add_argument('--eval-root', type=Path, required=True)
    p.add_argument('--hours', type=int, nargs='+', required=True)
    p.add_argument('--draws', type=int, default=2000)
    main(p.parse_args())
