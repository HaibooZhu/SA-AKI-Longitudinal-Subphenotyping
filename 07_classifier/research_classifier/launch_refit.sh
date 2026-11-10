#!/bin/bash
umask 077
HERE="$(cd "$(dirname "$0")" && pwd)"
B=${SAKI_CLASSIFIER_DIR:?set SAKI_CLASSIFIER_DIR}
PY=${SAKI_CLASSIFIER_PYTHON:?set SAKI_CLASSIFIER_PYTHON}
SRC=${SAKI_SOURCE_ROOT:?set SAKI_SOURCE_ROOT}
BASE=${SAKI_WINDOWS_ROOT:?set SAKI_WINDOWS_ROOT}
LEG=$HERE
LAB=${SAKI_EICU_UO_DIR:?set SAKI_EICU_UO_DIR}/primary/eicu_O_primary_labels.csv
cd $B
mkdir -p O/windows fidelity
nohup $PY $HERE/refit_window_O.py --source $SRC --baseline $BASE --legacy-scripts $LEG --root $B/fidelity/window_24h --hours 24 > logs/fidelity_24h.log 2>&1 &
echo "fidelity_24h $!" >> logs/pids.txt
for h in 6 12 18 24 30 36; do
  hh=$(printf %02d $h)
  nohup $PY $HERE/refit_window_O.py --source $SRC --baseline $BASE --legacy-scripts $LEG --root $B/O/windows/window_${hh}h --hours $h --eicu-labels $LAB > logs/O_${hh}h.log 2>&1 &
  echo "O_${hh}h $!" >> logs/pids.txt
done
sleep 2; cat logs/pids.txt
