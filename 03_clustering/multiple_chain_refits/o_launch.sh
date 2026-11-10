umask 077
export PATH="$(dirname "${SAKI_RSCRIPT:?set SAKI_RSCRIPT}"):$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T=${SAKI_EICU_UO_DIR:?set SAKI_EICU_UO_DIR}
C="$(cd "$(dirname "$0")" && pwd)/fa5d5ab11e34_run_cluster_chain.R"
P=$T/cluster/plans/eicu__r1_original_uo_na__K3.json
RS=${SAKI_RSCRIPT:?set SAKI_RSCRIPT to the Rscript of the mixAK environment}
cd $T
: > $T/logs/launch_pids.txt
for prof in base extended; do
  for c in 1 2 3 4 5 6 7 8; do
    j=eicu__r1_original_uo_na__K3__c${c}__${prof}__O01
    setsid nohup /usr/bin/time -v -o $T/logs/$j.resources.txt $RS --vanilla $C $T/cluster $P $c $prof > $T/logs/$j.log 2>&1 < /dev/null &
    echo "$j $!" >> $T/logs/launch_pids.txt
  done
done
sleep 20
date -u +"launched_utc=%Y-%m-%dT%H:%M:%SZ" | tee $T/logs/launch_time.txt
echo "running R chains:"; pgrep -f "eicu__r1_original_uo_na__K3.json" | wc -l
grep -l FAILED $T/logs/*__O01.log 2>/dev/null | wc -l
