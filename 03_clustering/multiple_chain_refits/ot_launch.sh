umask 077
export PATH="$(dirname "${SAKI_RSCRIPT:?set SAKI_RSCRIPT}"):$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T=${SAKI_EICU_UO_DIR:?set SAKI_EICU_UO_DIR}
C0="$(cd "$(dirname "$0")" && pwd)/fa5d5ab11e34_run_cluster_chain.R"
CQ=$T/code/run_cluster_chain_quickprofiles.R
P=$T/cluster/plans/eicu__r1_original_uo_na_icutrunc__K3.json
RS=${SAKI_RSCRIPT:?set SAKI_RSCRIPT to the Rscript of the mixAK environment}
cd $T
for prof in base r1depth quick; do
  C=$C0; [ "$prof" != "base" ] && C=$CQ
  for c in 1 2 3 4 5 6 7 8; do
    j=eicu__r1_original_uo_na_icutrunc__K3__c${c}__${prof}__O01
    setsid nohup /usr/bin/time -v -o $T/logs/$j.resources.txt $RS --vanilla $C $T/cluster $P $c $prof > $T/logs/$j.log 2>&1 < /dev/null &
    echo "$j $!" >> $T/logs/launch_pids.txt
  done
done
sleep 20
date -u +"trunc_launched_utc=%Y-%m-%dT%H:%M:%SZ" | tee -a $T/logs/launch_time.txt
echo "trunc chains running: $(pgrep -f icutrunc__K3.json | wc -l)"
grep -l FAILED $T/logs/*icutrunc*.log 2>/dev/null | wc -l
echo "O r1depth done: $(grep -l COMPLETED $T/cluster/runs/eicu__r1_original_uo_na__K3__*__r1depth__O01/status.json 2>/dev/null | wc -l)"
uptime
