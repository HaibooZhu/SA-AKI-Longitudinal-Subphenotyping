#!/bin/bash
umask 077
HERE="$(cd "$(dirname "$0")" && pwd)"
B=${SAKI_CLASSIFIER_DIR:?set SAKI_CLASSIFIER_DIR}
PY=${SAKI_CLASSIFIER_PYTHON:?set SAKI_CLASSIFIER_PYTHON}
cd $B
nohup $PY $HERE/evaluate_O.py --fit-root $B/fidelity --eval-root $B/fidelity_eval --hours 24 --draws 2000 > logs/eval_fidelity.log 2>&1 &
echo "eval_fidelity $!" >> logs/pids.txt
nohup $PY $HERE/evaluate_O.py --fit-root $B/O/windows --eval-root $B/O/eval --hours 6 12 18 24 30 36 --draws 2000 > logs/eval_O.log 2>&1 &
echo "eval_O $!" >> logs/pids.txt
nohup $PY $HERE/verify_sparse_shap_24h.py --root $B/O/windows > logs/shap_O.log 2>&1 &
echo "shap_O $!" >> logs/pids.txt
tail -3 logs/pids.txt
