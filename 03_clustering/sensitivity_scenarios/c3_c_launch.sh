umask 077
export PATH="$(dirname "${SAKI_RSCRIPT:?set SAKI_RSCRIPT}"):$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=${SAKI_EARLY_EVENTS_DIR:?set SAKI_EARLY_EVENTS_DIR}
C="$(cd "$(dirname "$0")/../multiple_chain_refits" && pwd)/run_cluster_chain_quickprofiles.R"
P=$W/cluster/plans/mimic__r1_original_deathtrunc__K3.json
RS=${SAKI_RSCRIPT:?set SAKI_RSCRIPT to the Rscript of the mixAK environment}
cd $W
: > $W/logs/launch_pids.txt
for c in 1 2 3 4 5 6 7 8; do
  j=mimic__r1_original_deathtrunc__K3__c${c}__r1depth__C301
  setsid nohup /usr/bin/time -v -o $W/logs/$j.resources.txt $RS --vanilla $C $W/cluster $P $c r1depth > $W/logs/$j.log 2>&1 < /dev/null &
  echo "$j $!" >> $W/logs/launch_pids.txt
done
sleep 30
date -u +"launched_utc=%Y-%m-%dT%H:%M:%SZ" | tee $W/logs/launch_time.txt
echo "runner_sha256=$(sha256sum $C | cut -d" " -f1)" >> $W/logs/launch_time.txt
pgrep -f "mimic__r1_original_deathtrunc__K3.json" | wc -l
grep -l -i "error\|FAILED" $W/logs/*__C301.log 2>/dev/null | wc -l
